//! Geometry-neutral basis enrichment for supports below blind-pocket folds.

use std::collections::{BTreeMap, BTreeSet};

use num_rational::BigRational as Q;

use crate::{
    constraint_system::Ratio,
    exact::projective::rational_tensor_equal,
    json::{self, Json},
    nurbs_body::{EmbeddedDesignEdge, FoldSegment, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

use super::{PreparationError, Result};

#[derive(Default)]
struct ParentPlan {
    degrees: BTreeSet<usize>,
    knots: BTreeMap<usize, Vec<Ratio>>,
}

#[derive(Default)]
struct AxisPlan(BTreeMap<String, ParentPlan>);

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

fn tangent_index(region: &BoundaryRegion, parent_axis: usize) -> Option<usize> {
    tangent_axes(region.axis)
        .iter()
        .position(|axis| *axis == parent_axis)
}

fn strictly_inside(value: Ratio, [lo, hi]: [Ratio; 2]) -> bool {
    lo.cmp_value(&value).is_lt() && value.cmp_value(&hi).is_lt()
}

fn mapped_parameter(
    link: &VolumeInterface,
    from_first: bool,
    from_axis: usize,
    value: Ratio,
) -> Option<(String, usize, Ratio)> {
    let (from, to) = if from_first {
        (&link.first, &link.second)
    } else {
        (&link.second, &link.first)
    };
    let from_tangent = tangent_index(from, from_axis)?;
    let interval = from.domain[from_tangent];
    if !strictly_inside(value, interval) {
        return None;
    }
    let [from_lo, from_hi] = interval;
    let (to_tangent, reverse) = if from_first {
        let target = if link.orientation.swap {
            1 - from_tangent
        } else {
            from_tangent
        };
        let reverse = if from_tangent == 0 {
            link.orientation.flip_first
        } else {
            link.orientation.flip_second
        };
        (target, reverse)
    } else {
        let output = if link.orientation.swap {
            1 - from_tangent
        } else {
            from_tangent
        };
        let reverse = if output == 0 {
            link.orientation.flip_first
        } else {
            link.orientation.flip_second
        };
        (output, reverse)
    };
    let [to_lo, to_hi] = to.domain[to_tangent];
    let t = value
        .checked_sub(from_lo)
        .ok()?
        .checked_div(from_hi.checked_sub(from_lo).ok()?)
        .ok()?;
    let t = if reverse {
        Ratio::one().checked_sub(t).ok()?
    } else {
        t
    };
    let target = to_lo
        .checked_add(to_hi.checked_sub(to_lo).ok()?.checked_mul(t).ok()?)
        .ok()?;
    Some((
        to.parent_id.clone(),
        tangent_axes(to.axis)[to_tangent],
        target,
    ))
}

fn add_degree(plan: &mut AxisPlan, parent: &str, face_axis: usize) {
    plan.0
        .entry(parent.to_owned())
        .or_default()
        .degrees
        .extend(tangent_axes(face_axis));
}

fn add_knot(plan: &mut AxisPlan, parent: String, axis: usize, knot: Ratio) {
    let knots = &mut plan
        .0
        .entry(parent)
        .or_default()
        .knots
        .entry(axis)
        .or_default();
    if !knots.contains(&knot) {
        knots.push(knot);
    }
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
        let mut cap_links = Vec::new();
        for link in &body.interfaces {
            let Some((fold_face, from_first)) = [&link.first, &link.second]
                .into_iter()
                .enumerate()
                .find_map(|(index, region)| {
                    Some((region, index == 0)).filter(|_| {
                        region.parent_id == fold.parent_id
                            && region.axis == fold.axial_axis
                            && region.upper == lower_side
                    })
                })
            else {
                continue;
            };
            let support_face = other_region(link, &fold.parent_id)?;
            if !supports.contains(&support_face.parent_id) {
                continue;
            }
            cap_links.push((link, fold_face, support_face, from_first));
        }
        if cap_links.len() != 2 {
            return None;
        }
        let crease_tangent =
            tangent_index(fold_cap_region(body, fold, lower_side)?, fold.crease_axis)?;
        for (link, fold_face, support_face, from_first) in cap_links {
            add_degree(&mut plan, &support_face.parent_id, support_face.axis);
            let [lo, hi] = fold_face.domain[crease_tangent];
            for contact in [Ratio::new(1, 2).ok()?, Ratio::new(3, 2).ok()?] {
                if strictly_inside(contact, [lo, hi]) {
                    let (support_id, support_axis, support_knot) =
                        mapped_parameter(link, from_first, fold.crease_axis, contact)?;
                    add_knot(&mut plan, support_id.clone(), support_axis, support_knot);
                    propagate_knot_to_floor(
                        body,
                        &mut plan,
                        &support_id,
                        support_axis,
                        support_knot,
                        &floors,
                    )?;
                }
            }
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
                    add_degree(&mut plan, &region.parent_id, region.axis);
                }
            }
        }
    }
    Some(plan)
}

fn fold_cap_region<'a>(
    body: &'a NurbsBody,
    fold: &FoldSegment,
    upper: bool,
) -> Option<&'a BoundaryRegion> {
    body.interfaces
        .iter()
        .flat_map(|link| [&link.first, &link.second])
        .find(|region| {
            region.parent_id == fold.parent_id
                && region.axis == fold.axial_axis
                && region.upper == upper
        })
}

fn propagate_knot_to_floor(
    body: &NurbsBody,
    plan: &mut AxisPlan,
    support_id: &str,
    support_axis: usize,
    support_knot: Ratio,
    floors: &BTreeSet<String>,
) -> Option<()> {
    let links = body
        .interfaces
        .iter()
        .filter(|link| {
            other_region(link, support_id).is_some_and(|region| floors.contains(&region.parent_id))
        })
        .collect::<Vec<_>>();
    if links.len() != 1 {
        return None;
    }
    let link = links[0];
    let support_is_first = link.first.parent_id == support_id;
    let support_face = if support_is_first {
        &link.first
    } else {
        &link.second
    };
    if tangent_index(support_face, support_axis).is_none() {
        return Some(());
    }
    let support_tangent = tangent_index(support_face, support_axis)?;
    if !strictly_inside(support_knot, support_face.domain[support_tangent]) {
        return Some(());
    }
    let (floor_id, floor_axis, floor_knot) =
        mapped_parameter(link, support_is_first, support_axis, support_knot)?;
    add_degree(
        plan,
        &floor_id,
        if support_is_first {
            link.second.axis
        } else {
            link.first.axis
        },
    );
    add_knot(plan, floor_id, floor_axis, floor_knot);
    Some(())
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
        for (parent, basis) in plan.0 {
            let target = combined.0.entry(parent).or_default();
            target.degrees.extend(basis.degrees);
            for (axis, knots) in basis.knots {
                let target_knots = target.knots.entry(axis).or_default();
                for knot in knots {
                    if !target_knots.contains(&knot) {
                        target_knots.push(knot);
                    }
                }
            }
        }
    }
    combined
}

fn exact_same_map(before: &NurbsVolume, after: &NurbsVolume) -> Result<()> {
    let mut common = before.clone();
    for axis in 0..3 {
        if common.degrees[axis] < after.degrees[axis] {
            common = common
                .elevate_degree(axis, after.degrees[axis])
                .map_err(|e| {
                    PreparationError::Assembly(format!("basis comparison elevation: {e:?}"))
                })?;
        }
        let mut unique = after.knots[axis].clone();
        unique.sort_by(|a, b| a.cmp_value(b));
        unique.dedup();
        for knot in unique {
            let target = after.knots[axis]
                .iter()
                .filter(|value| **value == knot)
                .count();
            let current = common.knots[axis]
                .iter()
                .filter(|value| **value == knot)
                .count();
            if target > current {
                common = common.insert_knot(axis, knot, target).map_err(|e| {
                    PreparationError::Assembly(format!("basis comparison knot insertion: {e:?}"))
                })?;
            }
        }
    }
    let old = common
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
                "basis preparation changed the stored parent map {}",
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
        let Some(target) = axes.0.get(&parent.id) else {
            continue;
        };
        for axis in &target.degrees {
            let degree = parent.degrees[*axis].max(2);
            *parent = parent.elevate_degree(*axis, degree).map_err(|e| {
                PreparationError::ArithmeticOverflow(format!("support basis elevation: {e:?}"))
            })?;
        }
        for (axis, knots) in &target.knots {
            let mut knots = knots.clone();
            knots.sort_by(|a, b| a.cmp_value(b));
            for knot in knots {
                let multiplicity = parent.knots[*axis]
                    .iter()
                    .filter(|existing| **existing == knot)
                    .count();
                if multiplicity < 2 {
                    *parent = parent.insert_knot(*axis, knot, 2).map_err(|e| {
                        PreparationError::ArithmeticOverflow(format!(
                            "contact knot insertion: {e:?}"
                        ))
                    })?;
                }
            }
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::incidence::Orientation;

    fn region(parent_id: &str, domain: [[Ratio; 2]; 2]) -> BoundaryRegion {
        BoundaryRegion {
            parent_id: parent_id.into(),
            axis: 2,
            upper: true,
            domain,
        }
    }

    #[test]
    fn partial_face_knot_mapping_rejects_endpoints_and_extrapolation() {
        let link = VolumeInterface {
            first: region(
                "floor",
                [
                    [Ratio::new(3, 4).unwrap(), Ratio::one()],
                    [Ratio::zero(), Ratio::one()],
                ],
            ),
            second: region(
                "support",
                [[Ratio::zero(), Ratio::one()], [Ratio::zero(), Ratio::one()]],
            ),
            orientation: Orientation {
                swap: false,
                flip_first: false,
                flip_second: false,
            },
        };
        let inside = mapped_parameter(&link, false, 0, Ratio::new(1, 2).unwrap()).unwrap();
        assert_eq!(inside, ("floor".into(), 0, Ratio::new(7, 8).unwrap()));
        for value in [
            Ratio::new(-1, 1).unwrap(),
            Ratio::zero(),
            Ratio::one(),
            Ratio::new(2, 1).unwrap(),
        ] {
            assert!(mapped_parameter(&link, false, 0, value).is_none());
        }

        // The inverse case occurs on the real pocket: the support side is
        // partial, so a contact knot outside that support domain must not be
        // extrapolated onto the floor parent.
        let support_partial = VolumeInterface {
            first: region(
                "support",
                [
                    [Ratio::new(3, 4).unwrap(), Ratio::one()],
                    [Ratio::zero(), Ratio::one()],
                ],
            ),
            second: region(
                "floor",
                [[Ratio::zero(), Ratio::one()], [Ratio::zero(), Ratio::one()]],
            ),
            orientation: Orientation {
                swap: false,
                flip_first: false,
                flip_second: false,
            },
        };
        assert_eq!(
            mapped_parameter(&support_partial, true, 0, Ratio::new(7, 8).unwrap()),
            Some(("floor".into(), 0, Ratio::new(1, 2).unwrap()))
        );
        for value in [
            Ratio::new(1, 2).unwrap(),
            Ratio::new(3, 4).unwrap(),
            Ratio::one(),
        ] {
            assert!(mapped_parameter(&support_partial, true, 0, value).is_none());
        }
    }

    #[test]
    fn interface_parameter_mapping_round_trips_all_orientations() {
        let third = Ratio::new(1, 3).unwrap();
        let first_domains = [
            [Ratio::new(2, 5).unwrap(), Ratio::new(4, 5).unwrap()],
            [Ratio::new(1, 8).unwrap(), Ratio::new(5, 8).unwrap()],
        ];
        let second_domains = [
            [Ratio::new(1, 5).unwrap(), Ratio::new(3, 5).unwrap()],
            [Ratio::new(1, 3).unwrap(), Ratio::new(5, 6).unwrap()],
        ];
        let interpolate = |interval: [Ratio; 2], parameter: Ratio| {
            interval[0]
                .checked_add(
                    interval[1]
                        .checked_sub(interval[0])
                        .unwrap()
                        .checked_mul(parameter)
                        .unwrap(),
                )
                .unwrap()
        };

        for swap in [false, true] {
            for flip_first in [false, true] {
                for flip_second in [false, true] {
                    let link = VolumeInterface {
                        first: region("a", first_domains),
                        second: region("b", second_domains),
                        orientation: Orientation {
                            swap,
                            flip_first,
                            flip_second,
                        },
                    };
                    for first_tangent in 0..2 {
                        let first_axis = tangent_axes(link.first.axis)[first_tangent];
                        let first_value = interpolate(first_domains[first_tangent], third);
                        let target_tangent = if swap {
                            1 - first_tangent
                        } else {
                            first_tangent
                        };
                        let output_flip = if first_tangent == 0 {
                            flip_first
                        } else {
                            flip_second
                        };
                        let parameter = if output_flip {
                            Ratio::one().checked_sub(third).unwrap()
                        } else {
                            third
                        };
                        let (target, axis, mapped) =
                            mapped_parameter(&link, true, first_axis, first_value).unwrap();
                        assert_eq!(target, "b");
                        assert_eq!(axis, tangent_axes(link.second.axis)[target_tangent]);
                        assert_eq!(
                            mapped,
                            interpolate(second_domains[target_tangent], parameter)
                        );

                        let (back_target, back_axis, back_value) =
                            mapped_parameter(&link, false, axis, mapped).unwrap();
                        assert_eq!(back_target, "a");
                        assert_eq!(back_axis, first_axis);
                        assert_eq!(back_value, first_value);
                    }
                }
            }
        }
    }
}
