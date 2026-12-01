//! Geometric recognition of a closed ring of ruled, orthogonally swept cells.
//!
//! The detector uses only exact incidence and the stored maps. In particular,
//! a recipe name or a circular-curve classification cannot admit a collar.

use std::collections::{BTreeMap, BTreeSet};

use num_rational::BigRational as Q;
use num_traits::Zero;

use crate::{
    bracket::BracketBlock,
    exact::vector::dot3_q,
    incidence::{enumerate_faces, BlockSide, Interface},
};

use super::local_edge_span::selection::{BlockEdgeSpan, ResolvedDesignChain};

#[cfg(test)]
#[path = "curved_collar_tests.rs"]
mod tests;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum CollarRefusal {
    OpenOrEmptyChain,
    AmbiguousSpan,
    MissingBlock,
    UnsupportedPrism,
    InvalidIncidence,
    AxialCycle,
    IncompleteClosedCollar,
}

/// A source cell in coordinates `(curve, wall-to-back, cap-to-interior)`.
/// Controls follow the selected chain, independently of the source axes.
#[derive(Clone, Debug)]
pub(crate) struct CollarLayer {
    pub source: usize,
    pub curve_axis: usize,
    pub radial_axis: usize,
    pub axial_axis: usize,
    pub wall_upper: bool,
    pub cap_upper: bool,
    pub curve_reversed: bool,
    pub curve: Vec<[Q; 4]>,
    pub back: Vec<[Q; 4]>,
    pub inward: [Q; 3],
}

#[derive(Clone, Debug)]
pub(crate) struct CollarColumn {
    /// Ordered from the selected cap toward the other exterior cap.
    pub layers: Vec<CollarLayer>,
}

fn point(control: &[i64; 4]) -> [Q; 3] {
    std::array::from_fn(|a| Q::new(control[a].into(), control[3].into()))
}

fn index(degrees: [usize; 3], ijk: [usize; 3]) -> usize {
    (ijk[0] * (degrees[1] + 1) + ijk[1]) * (degrees[2] + 1) + ijk[2]
}

fn layer(
    blocks: &[BracketBlock],
    source: usize,
    curve_axis: usize,
    radial_axis: usize,
    axial_axis: usize,
    wall_upper: bool,
    cap_upper: bool,
    curve_reversed: bool,
) -> Result<CollarLayer, CollarRefusal> {
    let b = &blocks[source];
    if b.degrees[radial_axis] != 1
        || b.degrees[axial_axis] != 1
        || b.controls.iter().any(|h| h[3] <= 0)
    {
        return Err(CollarRefusal::UnsupportedPrism);
    }
    let mut origin_index = [0; 3];
    origin_index[radial_axis] = usize::from(wall_upper);
    origin_index[axial_axis] = usize::from(cap_upper);
    let origin = point(&b.controls[index(b.degrees, origin_index)]);
    origin_index[axial_axis] = usize::from(!cap_upper);
    let other = point(&b.controls[index(b.degrees, origin_index)]);
    let inward: [Q; 3] = std::array::from_fn(|a| &other[a] - &origin[a]);
    if inward.iter().all(Zero::is_zero) {
        return Err(CollarRefusal::UnsupportedPrism);
    }
    let mut sides = [Vec::new(), Vec::new()];
    for i in 0..=b.degrees[curve_axis] {
        for (r, side) in sides.iter_mut().enumerate() {
            let mut ijk = [0; 3];
            ijk[curve_axis] = if curve_reversed {
                b.degrees[curve_axis] - i
            } else {
                i
            };
            ijk[radial_axis] = if wall_upper { 1 - r } else { r };
            ijk[axial_axis] = usize::from(cap_upper);
            let h = b.controls[index(b.degrees, ijk)];
            ijk[axial_axis] = usize::from(!cap_upper);
            let h1 = b.controls[index(b.degrees, ijk)];
            let p = point(&h);
            let p1 = point(&h1);
            let from_origin: [Q; 3] = std::array::from_fn(|a| &p[a] - &origin[a]);
            if h[3] != h1[3]
                || !dot3_q(&from_origin, &inward).is_zero()
                || (0..3).any(|a| &p1[a] - &p[a] != inward[a])
            {
                return Err(CollarRefusal::UnsupportedPrism);
            }
            side.push(h.map(|v| Q::from_integer(v.into())));
        }
    }
    let [curve, back] = sides;
    Ok(CollarLayer {
        source,
        curve_axis,
        radial_axis,
        axial_axis,
        wall_upper,
        cap_upper,
        curve_reversed,
        curve,
        back,
        inward,
    })
}

/// Transport one source tangential coordinate through an exact interface.
fn transport_axis(
    interface: &Interface,
    from: &BlockSide,
    axis: usize,
) -> Result<(usize, bool), CollarRefusal> {
    let a: Vec<_> = (0..3).filter(|x| *x != interface.first.axis).collect();
    let b: Vec<_> = (0..3).filter(|x| *x != interface.second.axis).collect();
    let o = interface.orientation;
    for i in 0..2 {
        let j = if o.swap { 1 - i } else { i };
        let reversed = if i == 0 { o.flip_first } else { o.flip_second };
        if from == &interface.first && a[i] == axis {
            return Ok((b[j], reversed));
        }
        if from == &interface.second && b[j] == axis {
            return Ok((a[i], reversed));
        }
    }
    Err(CollarRefusal::InvalidIncidence)
}

fn first_layer(
    blocks: &[BracketBlock],
    indices: &BTreeMap<&str, usize>,
    span: &BlockEdgeSpan,
) -> Result<CollarLayer, CollarRefusal> {
    let source = *indices
        .get(span.block.as_str())
        .ok_or(CollarRefusal::MissingBlock)?;
    let cap = span
        .fixed_sides
        .iter()
        .find(|s| s.axis == 2)
        .ok_or(CollarRefusal::UnsupportedPrism)?;
    let wall = span
        .fixed_sides
        .iter()
        .find(|s| s.axis != 2)
        .ok_or(CollarRefusal::UnsupportedPrism)?;
    layer(
        blocks,
        source,
        span.parameter_axis,
        wall.axis,
        cap.axis,
        wall.upper,
        cap.upper,
        !span.increasing_follows_chain,
    )
}

fn follow_column(
    blocks: &[BracketBlock],
    indices: &BTreeMap<&str, usize>,
    interface_by_side: &BTreeMap<BlockSide, &Interface>,
    exterior: &BTreeSet<BlockSide>,
    initial: CollarLayer,
) -> Result<CollarColumn, CollarRefusal> {
    let mut layers = vec![initial];
    let mut visited = BTreeSet::new();
    loop {
        let current = layers.last().ok_or(CollarRefusal::InvalidIncidence)?;
        if !visited.insert(current.source) {
            return Err(CollarRefusal::AxialCycle);
        }
        let exit = BlockSide {
            block: blocks[current.source].id.clone(),
            axis: current.axial_axis,
            upper: !current.cap_upper,
        };
        let Some(interface) = interface_by_side.get(&exit) else {
            return if exterior.contains(&exit) {
                Ok(CollarColumn { layers })
            } else {
                Err(CollarRefusal::IncompleteClosedCollar)
            };
        };
        let entry = if interface.first == exit {
            &interface.second
        } else {
            &interface.first
        };
        let (curve_axis, reverse_curve) = transport_axis(interface, &exit, current.curve_axis)?;
        let (radial_axis, reverse_radial) = transport_axis(interface, &exit, current.radial_axis)?;
        let source = *indices
            .get(entry.block.as_str())
            .ok_or(CollarRefusal::MissingBlock)?;
        let next = layer(
            blocks,
            source,
            curve_axis,
            radial_axis,
            entry.axis,
            current.wall_upper ^ reverse_radial,
            entry.upper,
            current.curve_reversed ^ reverse_curve,
        )?;
        if !crate::exact::rational_vectors_parallel(&current.inward, &next.inward)
            || dot3_q(&current.inward, &next.inward) <= Q::zero()
        {
            return Err(CollarRefusal::UnsupportedPrism);
        }
        layers.push(next);
    }
}

/// Recognize a complete closed collar and all its supporting axial layers.
pub(crate) fn detect_columns(
    blocks: &[BracketBlock],
    chain: &ResolvedDesignChain,
) -> Result<Vec<CollarColumn>, CollarRefusal> {
    detect_span_columns(blocks, &chain_spans(chain)?)
}

fn chain_spans(chain: &ResolvedDesignChain) -> Result<Vec<BlockEdgeSpan>, CollarRefusal> {
    if !chain.closed || chain.segments.is_empty() {
        return Err(CollarRefusal::OpenOrEmptyChain);
    }
    chain
        .segments
        .iter()
        .map(|segment| {
            let [span] = segment.block_spans.as_slice() else {
                return Err(CollarRefusal::AmbiguousSpan);
            };
            Ok(span.clone())
        })
        .collect::<Result<Vec<_>, _>>()
}

/// Recognize the selected closed prism layer without requiring every axial
/// neighbor to be a prism. Exact normal-aligned corner replacements preserve
/// those neighboring faces through cut propagation instead of rebuilding them.
pub(crate) fn detect_rim_layers(
    blocks: &[BracketBlock],
    chain: &ResolvedDesignChain,
) -> Result<Vec<CollarLayer>, CollarRefusal> {
    detect_rim_span_layers(blocks, &chain_spans(chain)?)
}

pub(crate) fn detect_rim_span_layers(
    blocks: &[BracketBlock],
    spans: &[BlockEdgeSpan],
) -> Result<Vec<CollarLayer>, CollarRefusal> {
    Ok(detect_impl(blocks, spans, false)?
        .into_iter()
        .map(|mut c| c.layers.remove(0))
        .collect())
}

/// Internal counterpart for an exactly subdivided, already resolved cycle.
pub(crate) fn detect_span_columns(
    blocks: &[BracketBlock],
    spans: &[BlockEdgeSpan],
) -> Result<Vec<CollarColumn>, CollarRefusal> {
    detect_impl(blocks, spans, true)
}

fn detect_impl(
    blocks: &[BracketBlock],
    spans: &[BlockEdgeSpan],
    follow_axial: bool,
) -> Result<Vec<CollarColumn>, CollarRefusal> {
    if spans.is_empty() {
        return Err(CollarRefusal::OpenOrEmptyChain);
    }
    let incidence = enumerate_faces(blocks).map_err(|_| CollarRefusal::InvalidIncidence)?;
    let exterior: BTreeSet<_> = incidence.exterior.into_iter().collect();
    let mut by_side = BTreeMap::new();
    for interface in &incidence.interfaces {
        by_side.insert(interface.first.clone(), interface);
        by_side.insert(interface.second.clone(), interface);
    }
    let indices: BTreeMap<_, _> = blocks
        .iter()
        .enumerate()
        .map(|(i, b)| (b.id.as_str(), i))
        .collect();
    let mut columns = Vec::new();
    for span in spans {
        let initial = first_layer(blocks, &indices, span)?;
        columns.push(if follow_axial {
            follow_column(blocks, &indices, &by_side, &exterior, initial)?
        } else {
            CollarColumn {
                layers: vec![initial],
            }
        });
    }
    let reference = &columns[0].layers[0];
    let origin: [Q; 3] = std::array::from_fn(|a| &reference.curve[0][a] / &reference.curve[0][3]);
    for column in &columns {
        let first = &column.layers[0];
        let difference: [Q; 3] =
            std::array::from_fn(|a| &first.curve[0][a] / &first.curve[0][3] - &origin[a]);
        if !crate::exact::rational_vectors_parallel(&reference.inward, &first.inward)
            || dot3_q(&reference.inward, &first.inward) <= Q::zero()
            || !dot3_q(&reference.inward, &difference).is_zero()
        {
            return Err(CollarRefusal::UnsupportedPrism);
        }
    }
    let mut selected = BTreeMap::new();
    for layer in columns.iter().flat_map(|column| &column.layers) {
        if selected.insert(layer.source, layer).is_some() {
            return Err(CollarRefusal::AmbiguousSpan);
        }
    }
    // Both curve endpoints must be internal seams of this complete ring.
    // This excludes unsupported open terminations and hidden branch fans.
    for layer in selected.values() {
        for upper in [false, true] {
            let side = BlockSide {
                block: blocks[layer.source].id.clone(),
                axis: layer.curve_axis,
                upper,
            };
            let interface = by_side
                .get(&side)
                .ok_or(CollarRefusal::IncompleteClosedCollar)?;
            let other = if interface.first == side {
                &interface.second
            } else {
                &interface.first
            };
            let neighbor = selected
                .get(
                    indices
                        .get(other.block.as_str())
                        .ok_or(CollarRefusal::MissingBlock)?,
                )
                .ok_or(CollarRefusal::IncompleteClosedCollar)?;
            if other.axis != neighbor.curve_axis {
                return Err(CollarRefusal::IncompleteClosedCollar);
            }
            let (radial_axis, radial_flip) = transport_axis(interface, &side, layer.radial_axis)?;
            let (axial_axis, axial_flip) = transport_axis(interface, &side, layer.axial_axis)?;
            if radial_axis != neighbor.radial_axis
                || axial_axis != neighbor.axial_axis
                || (layer.wall_upper ^ radial_flip) != neighbor.wall_upper
                || (layer.cap_upper ^ axial_flip) != neighbor.cap_upper
            {
                return Err(CollarRefusal::IncompleteClosedCollar);
            }
        }
    }
    Ok(columns)
}
