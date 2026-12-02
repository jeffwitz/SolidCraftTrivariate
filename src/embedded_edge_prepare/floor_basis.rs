//! Geometry-neutral basis enrichment for supports below blind-pocket folds.

use std::collections::{BTreeMap, BTreeSet};

use num_rational::BigRational as Q;

use crate::{
    exact::projective::rational_tensor_equal,
    json::{self, Json},
    nurbs_body::{EmbeddedDesignEdge, FoldSegment, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

use super::{PreparationError, Result};

#[derive(Default)]
struct AxisPlan(BTreeMap<String, BTreeSet<usize>>);

fn tangent_axes(normal: usize) -> [usize; 2] {
    match normal {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn roles(edge: &EmbeddedDesignEdge) -> Option<(String, [String; 2])> {
    let parse = |face: &str| -> Option<(String, String)> {
        let value = json::parse(face).ok()?;
        let fields = value.items().ok()?;
        Some((
            fields.first()?.text().ok()?.to_owned(),
            fields.get(1)?.text().ok()?.to_owned(),
        ))
    };
    let first = parse(&edge.adjacent_design_faces[0])?;
    let second = parse(&edge.adjacent_design_faces[1])?;
    (first.0 == second.0).then_some((first.0, [first.1, second.1]))
}

fn floor_parents(body: &NurbsBody, operation: &str) -> BTreeSet<String> {
    body.boundary_regions
        .iter()
        .filter(|region| {
            region.lineage.field("operation_id").and_then(Json::text) == Ok(operation)
                && region.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
        })
        .map(|region| region.region.parent_id.clone())
        .collect()
}

fn other_region<'a>(link: &'a VolumeInterface, parent_id: &str) -> Option<&'a BoundaryRegion> {
    if link.first.parent_id == parent_id {
        Some(&link.second)
    } else if link.second.parent_id == parent_id {
        Some(&link.first)
    } else {
        None
    }
}

fn floor_link_count(body: &NurbsBody, support: &str, floors: &BTreeSet<String>) -> usize {
    body.interfaces
        .iter()
        .filter(|link| {
            other_region(link, support).is_some_and(|region| floors.contains(&region.parent_id))
        })
        .count()
}

fn cap_supports(
    body: &NurbsBody,
    fold: &FoldSegment,
    floors: &BTreeSet<String>,
) -> BTreeMap<bool, BTreeSet<String>> {
    let mut by_side = BTreeMap::<bool, BTreeSet<String>>::new();
    for link in &body.interfaces {
        let Some(face) = [&link.first, &link.second]
            .into_iter()
            .find(|region| region.parent_id == fold.parent_id && region.axis == fold.axial_axis)
        else {
            continue;
        };
        let Some(support) = other_region(link, &fold.parent_id) else {
            continue;
        };
        if floor_link_count(body, &support.parent_id, floors) == 1 {
            by_side
                .entry(face.upper)
                .or_default()
                .insert(support.parent_id.clone());
        }
    }
    by_side
}

fn unique_floor_side(
    body: &NurbsBody,
    fold: &FoldSegment,
    floors: &BTreeSet<String>,
) -> Option<(bool, BTreeSet<String>)> {
    let candidates = cap_supports(body, fold, floors)
        .into_iter()
        .filter(|(_, parents)| parents.len() == 2)
        .collect::<Vec<_>>();
    (candidates.len() == 1).then(|| candidates.into_iter().next().unwrap())
}

fn stage_chain(body: &NurbsBody, edge: &EmbeddedDesignEdge, operation: &str) -> Option<AxisPlan> {
    let floors = floor_parents(body, operation);
    if floors.is_empty() || edge.segments.is_empty() {
        return None;
    }
    let mut plan = AxisPlan::default();
    for fold in &edge.segments {
        let (lower_side, supports) = unique_floor_side(body, fold, &floors)?;
        let mut cap_links = 0;
        for link in &body.interfaces {
            let Some(fold_face) = [&link.first, &link.second].into_iter().find(|region| {
                region.parent_id == fold.parent_id
                    && region.axis == fold.axial_axis
                    && region.upper == lower_side
            }) else {
                continue;
            };
            let support_face = other_region(link, &fold.parent_id)?;
            if !supports.contains(&support_face.parent_id) {
                continue;
            }
            cap_links += 1;
            plan.0
                .entry(support_face.parent_id.clone())
                .or_default()
                .extend(tangent_axes(support_face.axis));
            let _ = fold_face;
        }
        if cap_links != 2 {
            return None;
        }
        for support in &supports {
            let floor_links = body
                .interfaces
                .iter()
                .filter(|link| {
                    other_region(link, support)
                        .is_some_and(|region| floors.contains(&region.parent_id))
                })
                .collect::<Vec<_>>();
            if floor_links.len() != 1 {
                return None;
            }
            for link in floor_links {
                for region in [&link.first, &link.second] {
                    plan.0
                        .entry(region.parent_id.clone())
                        .or_default()
                        .extend(tangent_axes(region.axis));
                }
            }
        }
    }
    Some(plan)
}

fn axis_plan(body: &NurbsBody) -> AxisPlan {
    let mut combined = AxisPlan::default();
    for edge in &body.embedded_edges {
        let Some((operation, roles)) = roles(edge) else {
            continue;
        };
        if !roles.iter().all(|role| role == "pocket_wall") {
            continue;
        }
        let Some(plan) = stage_chain(body, edge, &operation) else {
            continue;
        };
        for (parent, axes) in plan.0 {
            combined.0.entry(parent).or_default().extend(axes);
        }
    }
    combined
}

fn exact_same_map(before: &NurbsVolume, after: &NurbsVolume) -> Result<()> {
    let old = before
        .extract_bezier()
        .map_err(|e| PreparationError::Assembly(format!("basis source extraction: {e:?}")))?;
    let new = after
        .extract_bezier()
        .map_err(|e| PreparationError::Assembly(format!("basis target extraction: {e:?}")))?;
    if old.len() != new.len() {
        return Err(PreparationError::Assembly(
            "basis enrichment changed the parent span partition".into(),
        ));
    }
    for (a, b) in old.iter().zip(&new) {
        if a.domain != b.domain {
            return Err(PreparationError::Assembly(
                "basis enrichment changed a parent span domain".into(),
            ));
        }
        let controls = |cell: &crate::nurbs_volume::BezierCellView| {
            cell.block
                .controls
                .iter()
                .map(|h| h.map(|x| Q::from_integer(x.into())))
                .collect::<Vec<_>>()
        };
        if !rational_tensor_equal(a.block.degrees, &controls(a), b.block.degrees, &controls(b))
            .map_err(|e| PreparationError::Assembly(format!("basis map comparison: {e:?}")))?
        {
            return Err(PreparationError::Assembly(format!(
                "degree elevation changed the stored parent map {}",
                before.id
            )));
        }
    }
    Ok(())
}

pub(super) fn prepare_support_basis(body: &mut NurbsBody) -> Result<()> {
    let axes = axis_plan(body);
    if axes.0.is_empty() {
        return Ok(());
    }
    let before = body.clone();
    for parent in &mut body.parents {
        let Some(target_axes) = axes.0.get(&parent.id) else {
            continue;
        };
        for axis in target_axes {
            let degree = parent.degrees[*axis].max(2);
            *parent = parent.elevate_degree(*axis, degree).map_err(|e| {
                PreparationError::ArithmeticOverflow(format!("support basis elevation: {e:?}"))
            })?;
        }
    }
    if body.parents.iter().map(|p| &p.id).collect::<Vec<_>>()
        != before.parents.iter().map(|p| &p.id).collect::<Vec<_>>()
        || body.boundary_regions != before.boundary_regions
        || body.embedded_edges != before.embedded_edges
    {
        return Err(PreparationError::Assembly(
            "support basis preparation changed topology or lineage".into(),
        ));
    }
    for original in &before.parents {
        exact_same_map(
            original,
            body.parent(&original.id)
                .map_err(|e| PreparationError::Assembly(e.into()))?,
        )?;
    }
    body.validate_structure()
        .map_err(|e| PreparationError::Assembly(format!("enriched interface audit: {e}")))?;
    Ok(())
}
