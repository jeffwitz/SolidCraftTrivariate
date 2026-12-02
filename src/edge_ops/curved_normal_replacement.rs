//! Local replacement when the existing ruled collar is an exact normal band.
//!
//! The admission predicate is a rational-function identity. It makes the
//! requested physical setback an exact tensor cut, which can propagate into
//! an earlier curved treatment without rebuilding that treatment's boundary.

use super::*;
use crate::{
    edge_ops::curved_collar::{detect_rim_layers, detect_rim_span_layers},
    exact::polynomial::{bernstein_to_power, is_zero, mul, scale, sub},
};

fn powers(curve: &Curve) -> [Vec<Q>; 4] {
    std::array::from_fn(|axis| {
        bernstein_to_power(&curve.iter().map(|h| h[axis].clone()).collect::<Vec<_>>())
    })
}

/// Determine t from one nonzero coordinate, then prove o-c=t(d-c) on the
/// complete rational span. A positive proportional weight gauge converts
/// this physical fraction to one constant homogeneous tensor parameter.
fn radial_parameter(
    layer: &CollarLayer,
    offset: &Curve,
) -> Result<Option<Q>, CollarAssemblyRefusal> {
    let c0 = curve_endpoint(&layer.curve, false);
    let d0 = curve_endpoint(&layer.back, false);
    let o0 = curve_endpoint(offset, false);
    let Some(axis) = (0..3).find(|a| d0[*a] != c0[*a]) else {
        return Ok(None);
    };
    let t = (&o0[axis] - &c0[axis]) / (&d0[axis] - &c0[axis]);
    let (c, d, o) = (powers(&layer.curve), powers(&layer.back), powers(offset));
    for k in 0..3 {
        let lhs = sub(
            &mul(&o[k], &mul(&c[3], &d[3])),
            &mul(&c[k], &mul(&o[3], &d[3])),
        );
        let rhs = sub(
            &mul(&d[k], &mul(&c[3], &o[3])),
            &mul(&c[k], &mul(&d[3], &o[3])),
        );
        if !is_zero(&sub(&lhs, &scale(&rhs, &t))) {
            return Ok(None);
        }
    }
    if t <= Q::zero() || t >= Q::one() {
        return Err(CollarAssemblyRefusal::OffsetOutsideCollar);
    }
    let gauge = &layer.curve[0][3] / &layer.back[0][3];
    if !is_zero(&sub(&c[3], &scale(&d[3], &gauge))) {
        return Ok(None);
    }
    Ok(Some(&t * &gauge / (Q::one() - &t + &t * gauge)))
}

fn normal_cuts(
    layers: &[CollarLayer],
    size: &Q,
    deviation: &Q,
    operation: &str,
) -> Result<Option<Vec<CutRequest>>, CollarAssemblyRefusal> {
    let mut cuts = Vec::new();
    let mut endpoints = Vec::new();
    for layer in layers {
        let spans =
            curved_band::offset_span(&layer.curve, &layer.back, &layer.inward, size, deviation)?;
        let [span] = spans.as_slice() else {
            return Ok(None);
        };
        if !span.error_bound.is_zero() || span.interval != [Q::zero(), Q::one()] {
            return Ok(None);
        }
        let Some(mut radial) = radial_parameter(layer, &span.offset)? else {
            return Ok(None);
        };
        let (_, height) = curved_band::unit_direction(&layer.inward)?;
        if size <= &Q::zero() || size >= &height {
            return Err(CollarAssemblyRefusal::SizeExceedsLayer);
        }
        let mut depth = size / height;
        if layer.wall_upper {
            radial = Q::one() - radial;
        }
        if layer.cap_upper {
            depth = Q::one() - depth;
        }
        for (axis, parameter) in [(layer.radial_axis, radial), (layer.axial_axis, depth)] {
            cuts.push(CutRequest {
                block: layer.source,
                axis,
                parameter: measure_parameter(&parameter)?,
                provenance: operation.into(),
            });
        }
        endpoints.push([
            curve_endpoint(&span.offset, false),
            curve_endpoint(&span.offset, true),
        ]);
    }
    for i in 0..endpoints.len() {
        if endpoints[i][1] != endpoints[(i + 1) % endpoints.len()][0] {
            return Err(CollarAssemblyRefusal::OffsetJoinMismatch);
        }
    }
    Ok(Some(cuts))
}

fn retain_children(
    result: &mut CollarAssembly,
    blocks: &[BracketBlock],
    plan: &PropagatedPlan,
    replaced: &BTreeSet<usize>,
) {
    let changed: BTreeSet<_> = plan.cuts.iter().map(|cut| cut.block).collect();
    let retained_cut_children: BTreeSet<_> = plan
        .source_to_children
        .iter()
        .enumerate()
        .filter(|(index, _)| changed.contains(index))
        .flat_map(|(_, (_, children))| children.iter().cloned())
        .collect();
    for (index, block) in plan.blocks.iter().enumerate() {
        if !replaced.contains(&index) {
            result.blocks.push(block.clone());
            if retained_cut_children.contains(&block.id) {
                result.affected_output_blocks.push(block.id.clone());
            }
        }
    }
    for boundary in &plan.boundary_children {
        if replaced.contains(&boundary.child_block) {
            continue;
        }
        result.source_faces.push((
            BlockSide {
                block: plan.blocks[boundary.child_block].id.clone(),
                axis: boundary.axis,
                upper: boundary.upper,
            },
            BlockSide {
                block: blocks[boundary.source_block].id.clone(),
                axis: boundary.axis,
                upper: boundary.upper,
            },
        ));
    }
}

fn replace_corners(
    result: &mut CollarAssembly,
    blocks: &[BracketBlock],
    corners: Vec<CollarLayer>,
    size: &Q,
    fillet: bool,
    operation: &str,
) -> Result<(), CollarAssemblyRefusal> {
    for layer in corners {
        let (unit, height) = curved_band::unit_direction(&layer.inward)?;
        if &height != size {
            return Err(CollarAssemblyRefusal::SizeExceedsLayer);
        }
        let id = format!("{}::{}::normal", blocks[layer.source].id, operation);
        let tile = curved_band::normal_tile(id, &layer.curve, &layer.back, &unit, size, fillet)?;
        require_source_orientation(&layer, &tile)?;
        result.volume_charts.push(VolumeChart {
            source: layer.curve,
            offset: layer.back,
            unit_inward: unit,
        });
        result.treatment_faces.push(candidate_side(&tile, 1, true));
        result.constructed_blocks.push(tile.block.id.clone());
        result.affected_output_blocks.push(tile.block.id.clone());
        result.blocks.push(tile.block);
    }
    Ok(())
}

/// None means this geometric class does not admit a constant normal cut.
/// The general closed-collar constructor may then be attempted by the caller.
pub(super) fn try_assemble(
    blocks: &[BracketBlock],
    chain: &ResolvedDesignChain,
    size: &Q,
    fillet: bool,
    deviation: &Q,
    operation: &str,
) -> Result<Option<CollarAssembly>, CollarAssemblyRefusal> {
    let layers = detect_rim_layers(blocks, chain).map_err(CollarAssemblyRefusal::Detection)?;
    let Some(cuts) = normal_cuts(&layers, size, deviation, operation)? else {
        return Ok(None);
    };
    let plan = close_local_edge_span(blocks, &cuts, blocks.len().saturating_mul(64).max(10_000))
        .map_err(CollarAssemblyRefusal::Propagation)?
        .propagation;
    let spans = refined_spans(blocks, chain, &plan)?;
    let corners =
        detect_rim_span_layers(&plan.blocks, &spans).map_err(CollarAssemblyRefusal::Detection)?;
    let replaced: BTreeSet<_> = corners.iter().map(|layer| layer.source).collect();
    let mut result = CollarAssembly {
        coverage_method: "whole-span rational normal-field identity converts physical setback to exact isoparametric cuts; globally propagated restrictions preserve the source partition, and only selected corner rectangles are replaced by retained normal templates",
        blocks: Vec::new(),
        source_faces: Vec::new(),
        treatment_faces: Vec::new(),
        offset_error_bound: Q::zero(),
        propagated_cut_count: plan.propagated_cut_count,
        constructed_blocks: Vec::new(),
        affected_output_blocks: Vec::new(),
        volume_charts: Vec::new(),
    };
    retain_children(&mut result, blocks, &plan, &replaced);
    replace_corners(&mut result, &plan.blocks, corners, size, fillet, operation)?;
    Ok(Some(result))
}
