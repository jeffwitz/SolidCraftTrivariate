//! Complete closed-collar replacement with exact source-boundary transfers.
//!
//! The offset is an imposed physical curve, not an isoparametric restriction
//! of the old collar. Rebuilding the entire closed ring permits its internal
//! seams to move while retaining both original boundary loops.

use std::collections::{BTreeMap, BTreeSet};

use num_rational::BigRational as Q;
use num_traits::{One, ToPrimitive, Zero};

use crate::{
    bracket::BracketBlock,
    incidence::BlockSide,
    local_edge_span_propagation::{close_local_edge_span, LocalEdgeSpanRefusal},
    mapped_cut_propagation::{CutParameter, CutRequest, PropagatedPlan},
};

use super::{
    curved_band::{self, Curve, CurvedBandRefusal, CurvedPiece, NormalOffsetSpan},
    curved_collar::{
        detect_columns, detect_span_columns, CollarColumn, CollarLayer, CollarRefusal,
    },
    local_edge_span::selection::{BlockEdgeSpan, ResolvedDesignChain},
};

#[path = "curved_normal_replacement.rs"]
mod normal_replacement;

#[derive(Debug)]
pub(crate) enum CollarAssemblyRefusal {
    Detection(CollarRefusal),
    Construction(CurvedBandRefusal),
    Propagation(LocalEdgeSpanRefusal),
    SizeExceedsLayer,
    OffsetOutsideCollar,
    OffsetSubdivisionUnresolved,
    OffsetJoinMismatch,
    InvalidBoundaryTransfer,
    ArithmeticOverflow,
}

impl From<CurvedBandRefusal> for CollarAssemblyRefusal {
    fn from(value: CurvedBandRefusal) -> Self {
        Self::Construction(value)
    }
}

/// A candidate plus constructive provenance. The caller must certify its
/// geometry and require every exterior side to have exactly one owner.
pub(crate) struct CollarAssembly {
    pub coverage_method: &'static str,
    pub blocks: Vec<BracketBlock>,
    pub source_faces: Vec<(BlockSide, BlockSide)>,
    pub treatment_faces: Vec<BlockSide>,
    pub offset_error_bound: Q,
    pub propagated_cut_count: usize,
    /// Every replacement cell requiring a recomputed normal/ruled certificate.
    pub constructed_blocks: Vec<String>,
    /// Replacement cells and retained descendants of propagated cuts.
    pub affected_output_blocks: Vec<String>,
    pub volume_charts: Vec<VolumeChart>,
}

pub(crate) struct VolumeChart {
    pub source: Curve,
    pub offset: Curve,
    pub unit_inward: [Q; 3],
}

fn measure_parameter(value: &Q) -> Result<CutParameter, CollarAssemblyRefusal> {
    CutParameter::new(
        value
            .numer()
            .to_i128()
            .ok_or(CollarAssemblyRefusal::ArithmeticOverflow)?,
        value
            .denom()
            .to_i128()
            .ok_or(CollarAssemblyRefusal::ArithmeticOverflow)?,
    )
    .map_err(|_| CollarAssemblyRefusal::ArithmeticOverflow)
}

fn initial_cuts(
    columns: &[CollarColumn],
    size: &Q,
    deviation: &Q,
    operation: &str,
) -> Result<Vec<CutRequest>, CollarAssemblyRefusal> {
    let mut cuts = Vec::new();
    for column in columns {
        let l = &column.layers[0];
        let (_, height) = curved_band::unit_direction(&l.inward)?;
        if size <= &Q::zero() || size >= &height {
            return Err(CollarAssemblyRefusal::SizeExceedsLayer);
        }
        let depth = size / height;
        let depth = if l.cap_upper { Q::one() - depth } else { depth };
        cuts.push(CutRequest {
            block: l.source,
            axis: l.axial_axis,
            parameter: measure_parameter(&depth)?,
            provenance: operation.into(),
        });
        let offsets = curved_band::offset_span(&l.curve, &l.back, &l.inward, size, deviation)?;
        for span in offsets.iter().skip(1) {
            let mut parameter = span.interval[0].clone();
            if l.curve_reversed {
                parameter = Q::one() - parameter;
            }
            cuts.push(CutRequest {
                block: l.source,
                axis: l.curve_axis,
                parameter: measure_parameter(&parameter)?,
                provenance: operation.into(),
            });
        }
    }
    Ok(cuts)
}

fn edge_point(block: &BracketBlock, span: &BlockEdgeSpan, end: bool) -> [Q; 3] {
    let mut ijk = [0; 3];
    ijk[span.parameter_axis] = if end {
        block.degrees[span.parameter_axis]
    } else {
        0
    };
    for side in &span.fixed_sides {
        ijk[side.axis] = if side.upper {
            block.degrees[side.axis]
        } else {
            0
        };
    }
    let h = block.controls
        [(ijk[0] * (block.degrees[1] + 1) + ijk[1]) * (block.degrees[2] + 1) + ijk[2]];
    std::array::from_fn(|a| Q::new(h[a].into(), h[3].into()))
}

/// Restrict resolved spans by exact boundary-child incidence, then order the
/// resulting cycle by exact endpoint equality. No child identifier is parsed.
fn refined_spans(
    original: &[BracketBlock],
    chain: &ResolvedDesignChain,
    plan: &PropagatedPlan,
) -> Result<Vec<BlockEdgeSpan>, CollarAssemblyRefusal> {
    let indices: BTreeMap<_, _> = original
        .iter()
        .enumerate()
        .map(|(i, b)| (b.id.as_str(), i))
        .collect();
    let mut by_start = BTreeMap::new();
    let mut first_point = None;
    for segment in &chain.segments {
        let [span] = segment.block_spans.as_slice() else {
            return Err(CollarAssemblyRefusal::InvalidBoundaryTransfer);
        };
        let source = *indices
            .get(span.block.as_str())
            .ok_or(CollarAssemblyRefusal::InvalidBoundaryTransfer)?;
        let mut uses = BTreeMap::<usize, BTreeSet<usize>>::new();
        for child in plan
            .boundary_children
            .iter()
            .filter(|c| c.source_block == source)
        {
            for (i, side) in span.fixed_sides.iter().enumerate() {
                if child.axis == side.axis && child.upper == side.upper {
                    uses.entry(child.child_block).or_default().insert(i);
                }
            }
        }
        first_point.get_or_insert_with(|| {
            edge_point(&original[source], span, !span.increasing_follows_chain)
        });
        for (index, sides) in uses.into_iter().filter(|(_, s)| s.len() == 2) {
            let _ = sides;
            let block = &plan.blocks[index];
            let mut next = span.clone();
            next.block = block.id.clone();
            for side in &mut next.fixed_sides {
                side.block = block.id.clone();
            }
            let start = edge_point(block, &next, !next.increasing_follows_chain);
            let end = edge_point(block, &next, next.increasing_follows_chain);
            if by_start.insert(start, (next, end)).is_some() {
                return Err(CollarAssemblyRefusal::InvalidBoundaryTransfer);
            }
        }
    }
    let first = first_point.ok_or(CollarAssemblyRefusal::InvalidBoundaryTransfer)?;
    let mut position = first.clone();
    let mut result = Vec::new();
    while let Some((span, end)) = by_start.remove(&position) {
        result.push(span);
        position = end;
    }
    if !by_start.is_empty() || position != first || result.is_empty() {
        return Err(CollarAssemblyRefusal::InvalidBoundaryTransfer);
    }
    Ok(result)
}

fn curve_endpoint(curve: &Curve, upper: bool) -> [Q; 3] {
    let h = if upper {
        &curve[curve.len() - 1]
    } else {
        &curve[0]
    };
    std::array::from_fn(|a| &h[a] / &h[3])
}

fn offsets(
    columns: &[CollarColumn],
    size: &Q,
    deviation: &Q,
) -> Result<Vec<NormalOffsetSpan>, CollarAssemblyRefusal> {
    let mut offsets = Vec::new();
    for column in columns {
        let l = &column.layers[0];
        let mut spans = curved_band::offset_span(&l.curve, &l.back, &l.inward, size, deviation)?;
        if spans.len() != 1 || spans[0].interval != [Q::zero(), Q::one()] {
            return Err(CollarAssemblyRefusal::OffsetSubdivisionUnresolved);
        }
        offsets.push(spans.remove(0));
    }
    for i in 0..offsets.len() {
        let a = &offsets[i];
        let b = &offsets[(i + 1) % offsets.len()];
        for (left, right) in [
            (&a.source, &b.source),
            (&a.offset, &b.offset),
            (&a.back, &b.back),
        ] {
            if curve_endpoint(left, true) != curve_endpoint(right, false) {
                return Err(CollarAssemblyRefusal::OffsetJoinMismatch);
            }
        }
    }
    Ok(offsets)
}

fn translated(curve: &Curve, translation: &[Q; 3]) -> Curve {
    curve
        .iter()
        .map(|h| {
            std::array::from_fn(|a| {
                if a == 3 {
                    h[3].clone()
                } else {
                    &h[a] + &translation[a] * &h[3]
                }
            })
        })
        .collect()
}

fn candidate_side(piece: &CurvedPiece, axis: usize, upper: bool) -> BlockSide {
    BlockSide {
        block: piece.block.id.clone(),
        axis,
        upper,
    }
}

/// A positive source map fixes the orientation of its normalized chart.
/// Reversing a candidate curve axis must undo exactly this normalization;
/// it must never hide an offset that has passed the original back boundary.
fn require_source_orientation(
    layer: &CollarLayer,
    piece: &CurvedPiece,
) -> Result<(), CollarAssemblyRefusal> {
    let axes = [layer.curve_axis, layer.radial_axis, layer.axial_axis];
    let inversions = (0..3)
        .flat_map(|i| (i + 1..3).map(move |j| (i, j)))
        .filter(|&(i, j)| axes[i] > axes[j])
        .count();
    let reversed =
        (inversions % 2 != 0) ^ layer.curve_reversed ^ layer.wall_upper ^ layer.cap_upper;
    if piece.curve_reversed != reversed {
        return Err(CollarAssemblyRefusal::OffsetOutsideCollar);
    }
    Ok(())
}

fn source_side(
    blocks: &[BracketBlock],
    layer: &CollarLayer,
    axis: usize,
    upper: bool,
) -> BlockSide {
    BlockSide {
        block: blocks[layer.source].id.clone(),
        axis,
        upper,
    }
}

fn transfer(
    result: &mut CollarAssembly,
    ancestry: &BTreeMap<BlockSide, BlockSide>,
    candidate: BlockSide,
    source: BlockSide,
) {
    if let Some(original) = ancestry.get(&source) {
        result.source_faces.push((candidate, original.clone()));
    }
}

/// Preserve radial and cap owners. Curve endpoints are seams of the selected
/// closed collar, so they cannot acquire exterior provenance here.
fn add_ruled(
    result: &mut CollarAssembly,
    ancestry: &BTreeMap<BlockSide, BlockSide>,
    blocks: &[BracketBlock],
    layer: &CollarLayer,
    piece: CurvedPiece,
    ring: bool,
) -> Result<(), CollarAssemblyRefusal> {
    require_source_orientation(layer, &piece)?;
    let (radial_upper, source_upper) = if ring {
        (false, layer.wall_upper)
    } else {
        (true, !layer.wall_upper)
    };
    transfer(
        result,
        ancestry,
        candidate_side(&piece, 1, radial_upper),
        source_side(blocks, layer, layer.radial_axis, source_upper),
    );
    for upper in [false, true] {
        transfer(
            result,
            ancestry,
            candidate_side(&piece, 2, upper),
            source_side(blocks, layer, layer.axial_axis, layer.cap_upper ^ upper),
        );
    }
    result.constructed_blocks.push(piece.block.id.clone());
    result.blocks.push(piece.block);
    Ok(())
}

fn residuals(
    blocks: &[BracketBlock],
    columns: &[CollarColumn],
    offsets: &[NormalOffsetSpan],
    operation: &str,
) -> Result<Vec<CurvedPiece>, CollarAssemblyRefusal> {
    let mut strips = Vec::new();
    for (column, offset) in columns.iter().zip(offsets) {
        let origin = curve_endpoint(&column.layers[0].curve, false);
        for layer in &column.layers {
            let point = curve_endpoint(&layer.curve, false);
            let displacement = std::array::from_fn(|a| &point[a] - &origin[a]);
            strips.push(curved_band::residual::Strip {
                id: format!("{}::{operation}::residual", blocks[layer.source].id),
                front: translated(&offset.offset, &displacement),
                back: &layer.back,
                inward: &layer.inward,
            });
        }
    }
    Ok(curved_band::residual::build(&strips)?)
}

fn replace_column(
    residuals: &mut impl Iterator<Item = CurvedPiece>,
    result: &mut CollarAssembly,
    ancestry: &BTreeMap<BlockSide, BlockSide>,
    blocks: &[BracketBlock],
    column: &CollarColumn,
    offset: &NormalOffsetSpan,
    size: &Q,
    fillet: bool,
    operation: &str,
) -> Result<(), CollarAssemblyRefusal> {
    let first = &column.layers[0];
    let (unit, height) = curved_band::unit_direction(&first.inward)?;
    if &height != size {
        return Err(CollarAssemblyRefusal::SizeExceedsLayer);
    }
    result.volume_charts.push(VolumeChart {
        source: first.curve.clone(),
        offset: offset.offset.clone(),
        unit_inward: unit.clone(),
    });
    let origin = curve_endpoint(&first.curve, false);
    for (ordinal, layer) in column.layers.iter().enumerate() {
        let point = curve_endpoint(&layer.curve, false);
        let displacement = std::array::from_fn(|a| &point[a] - &origin[a]);
        let moved_offset = translated(&offset.offset, &displacement);
        let prefix = format!("{}::{}", blocks[layer.source].id, operation);
        let residual = residuals
            .next()
            .ok_or(CollarAssemblyRefusal::InvalidBoundaryTransfer)?;
        add_ruled(result, ancestry, blocks, layer, residual, false)?;
        if ordinal == 0 {
            let tile = curved_band::normal_tile(
                format!("{prefix}::normal"),
                &layer.curve,
                &moved_offset,
                &unit,
                size,
                fillet,
            )?;
            require_source_orientation(layer, &tile)?;
            result.treatment_faces.push(candidate_side(&tile, 1, true));
            result.constructed_blocks.push(tile.block.id.clone());
            result.blocks.push(tile.block);
        } else {
            let ring = curved_band::ruled_extrusion(
                format!("{prefix}::ring"),
                &layer.curve,
                &moved_offset,
                &layer.inward,
                [Q::zero(), Q::one()],
            )?;
            add_ruled(result, ancestry, blocks, layer, ring, true)?;
        }
    }
    Ok(())
}

/// Assemble a complete candidate. Exact whole-domain geometric certificates
/// and the final shell/provenance audit are mandatory caller postconditions.
pub(crate) fn assemble_closed_collar(
    blocks: &[BracketBlock],
    chain: &ResolvedDesignChain,
    size: &Q,
    fillet: bool,
    deviation: &Q,
    operation: &str,
) -> Result<CollarAssembly, CollarAssemblyRefusal> {
    if let Some(result) =
        normal_replacement::try_assemble(blocks, chain, size, fillet, deviation, operation)?
    {
        return Ok(result);
    }
    let columns = detect_columns(blocks, chain).map_err(CollarAssemblyRefusal::Detection)?;
    let cuts = initial_cuts(&columns, size, deviation, operation)?;
    let plan = close_local_edge_span(blocks, &cuts, blocks.len().saturating_mul(64).max(10_000))
        .map_err(CollarAssemblyRefusal::Propagation)?
        .propagation;
    let spans = refined_spans(blocks, chain, &plan)?;
    let columns =
        detect_span_columns(&plan.blocks, &spans).map_err(CollarAssemblyRefusal::Detection)?;
    let offsets = offsets(&columns, size, deviation)?;
    let replaced: BTreeSet<_> = columns
        .iter()
        .flat_map(|c| c.layers.iter().map(|l| l.source))
        .collect();
    let mut ancestry = BTreeMap::new();
    for child in &plan.boundary_children {
        ancestry.insert(
            BlockSide {
                block: plan.blocks[child.child_block].id.clone(),
                axis: child.axis,
                upper: child.upper,
            },
            BlockSide {
                block: blocks[child.source_block].id.clone(),
                axis: child.axis,
                upper: child.upper,
            },
        );
    }
    let mut result = CollarAssembly {
        coverage_method: "complete closed collar reconstruction with unchanged boundary loops, oriented exact seams and positive normal/ruled charts; retained normal templates partition the cap band",
        blocks: Vec::new(),
        source_faces: Vec::new(),
        treatment_faces: Vec::new(),
        offset_error_bound: offsets
            .iter()
            .map(|o| o.error_bound.clone())
            .max()
            .unwrap_or_else(Q::zero),
        propagated_cut_count: plan.propagated_cut_count,
        constructed_blocks: Vec::new(),
        affected_output_blocks: Vec::new(),
        volume_charts: Vec::new(),
    };
    for (index, block) in plan.blocks.iter().enumerate() {
        if replaced.contains(&index) {
            continue;
        }
        result.blocks.push(block.clone());
        for axis in 0..3 {
            for upper in [false, true] {
                let side = BlockSide {
                    block: block.id.clone(),
                    axis,
                    upper,
                };
                transfer(&mut result, &ancestry, side.clone(), side);
            }
        }
    }
    let mut residuals = residuals(&plan.blocks, &columns, &offsets, operation)?.into_iter();
    for (column, offset) in columns.iter().zip(&offsets) {
        replace_column(
            &mut residuals,
            &mut result,
            &ancestry,
            &plan.blocks,
            column,
            offset,
            size,
            fillet,
            operation,
        )?;
    }
    let cut_sources: BTreeSet<_> = plan.cuts.iter().map(|cut| cut.block).collect();
    let retained_cut_children: BTreeSet<_> = plan
        .source_to_children
        .iter()
        .enumerate()
        .filter(|(index, _)| cut_sources.contains(index))
        .flat_map(|(_, (_, children))| children.iter().cloned())
        .collect();
    let constructed: BTreeSet<_> = result.constructed_blocks.iter().cloned().collect();
    result.affected_output_blocks = result
        .blocks
        .iter()
        .filter(|block| {
            constructed.contains(&block.id) || retained_cut_children.contains(&block.id)
        })
        .map(|block| block.id.clone())
        .collect();
    Ok(result)
}
