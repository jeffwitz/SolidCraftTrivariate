//! Exact transfer of an edited terminal trace to a persistent adjacent parent.

use crate::{
    constraint_system::Ratio,
    incidence::Orientation,
    nurbs_body::NurbsBody,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::{BezierCellView, NurbsVolume},
};
use num_rational::BigRational as Q;
use num_traits::{ToPrimitive, Zero};
use std::collections::BTreeMap;

fn q(value: Ratio) -> Q {
    Q::new(value.numerator().into(), value.denominator().into())
}

fn ratio(value: &Q) -> Result<Ratio, String> {
    Ratio::new(
        value
            .numer()
            .to_i128()
            .ok_or_else(|| "mapped parameter numerator overflow".to_owned())?,
        value
            .denom()
            .to_i128()
            .ok_or_else(|| "mapped parameter denominator overflow".to_owned())?,
    )
    .map_err(|error| error.to_owned())
}

fn tangents(axis: usize) -> [usize; 2] {
    match axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn index(shape: [usize; 3], [u, v, w]: [usize; 3]) -> usize {
    (u * shape[1] + v) * shape[2] + w
}

fn boundary(parent: &NurbsVolume, region: &BoundaryRegion) -> Ratio {
    let at = if region.upper {
        parent.shape[region.axis]
    } else {
        parent.degrees[region.axis]
    };
    parent.knots[region.axis][at]
}

fn inside(value: Ratio, [lo, hi]: [Ratio; 2]) -> bool {
    lo.cmp_value(&value).is_le() && value.cmp_value(&hi).is_le()
}

fn face_cells(
    parent: &NurbsVolume,
    region: &BoundaryRegion,
) -> Result<Vec<BezierCellView>, String> {
    let fixed = boundary(parent, region);
    let axes = tangents(region.axis);
    parent
        .extract_bezier()
        .map_err(|error| format!("face extraction {}: {error:?}", parent.id))
        .map(|cells| {
            cells
                .into_iter()
                .filter(|cell| {
                    cell.domain[region.axis][usize::from(region.upper)] == fixed
                        && axes.iter().enumerate().all(|(i, axis)| {
                            inside(cell.domain[*axis][0], region.domain[i])
                                && inside(cell.domain[*axis][1], region.domain[i])
                        })
                })
                .collect()
        })
}

fn mapped_interval(
    source: [Ratio; 2],
    source_domain: [Ratio; 2],
    target_domain: [Ratio; 2],
    reverse: bool,
) -> Result<[Ratio; 2], String> {
    let s0 = q(source[0]);
    let s1 = q(source[1]);
    let a = q(source_domain[0]);
    let b = q(source_domain[1]);
    let c = q(target_domain[0]);
    let d = q(target_domain[1]);
    if b <= a {
        return Err("empty source interface interval".into());
    }
    let local = |value: &Q| (value - &a) / (&b - &a);
    let map = |t: Q| {
        let t = if reverse {
            Q::from_integer(1.into()) - t
        } else {
            t
        };
        &c + (&d - &c) * t
    };
    let endpoints = [map(local(&s0)), map(local(&s1))];
    let lo = endpoints[0].clone().min(endpoints[1].clone());
    let hi = endpoints[0].clone().max(endpoints[1].clone());
    Ok([ratio(&lo)?, ratio(&hi)?])
}

fn map_axes(
    source_is_first: bool,
    orientation: Orientation,
    source_region: &BoundaryRegion,
    target_region: &BoundaryRegion,
) -> [([usize; 2], [usize; 2], bool); 2] {
    std::array::from_fn(|output| {
        let source_tangent = if source_is_first {
            output
        } else if orientation.swap {
            1 - output
        } else {
            output
        };
        let target_tangent = if source_is_first && orientation.swap {
            1 - output
        } else {
            output
        };
        let reverse = if output == 0 {
            orientation.flip_first
        } else {
            orientation.flip_second
        };
        (
            [tangents(source_region.axis)[source_tangent], source_tangent],
            [tangents(target_region.axis)[target_tangent], target_tangent],
            reverse,
        )
    })
}

fn refine_trace_axis(
    parent: &mut NurbsVolume,
    axis: usize,
    interface_domain: [Ratio; 2],
    other_knots: &[Ratio],
    other_domain: [Ratio; 2],
    reverse: bool,
) -> Result<(), String> {
    let domain = parent
        .domain()
        .map_err(|error| format!("trace parent domain: {error:?}"))?[axis];
    let mut breaks = interface_domain.to_vec();
    breaks.extend(
        parent.knots[axis]
            .iter()
            .copied()
            .filter(|&knot| inside(knot, interface_domain)),
    );
    for &knot in other_knots {
        if inside(knot, other_domain) {
            breaks.push(mapped_interval([knot; 2], other_domain, interface_domain, reverse)?[0]);
        }
    }
    breaks.sort_by(Ratio::cmp_value);
    breaks.dedup();
    let degree = parent.degrees[axis];
    for knot in breaks {
        if domain[0].cmp_value(&knot).is_lt()
            && knot.cmp_value(&domain[1]).is_lt()
            && parent.knots[axis]
                .iter()
                .filter(|&&value| value == knot)
                .count()
                < degree
        {
            *parent = parent.insert_knot(axis, knot, degree).map_err(|error| {
                format!(
                    "terminal trace refinement {} axis {axis} at {knot:?}: {error:?}",
                    parent.id
                )
            })?;
        }
    }
    Ok(())
}

fn cell_span(parent: &NurbsVolume, cell: &BezierCellView) -> Result<[usize; 3], String> {
    let mut span = [0; 3];
    for axis in 0..3 {
        let mut intervals = Vec::new();
        for pair in parent.knots[axis].windows(2) {
            if pair[0].cmp_value(&pair[1]).is_lt() {
                if parent.knots[axis]
                    .iter()
                    .filter(|knot| **knot == pair[0])
                    .count()
                    < parent.degrees[axis]
                    && pair[0] != parent.knots[axis][parent.degrees[axis]]
                {
                    return Err(format!("{} axis {axis} is not Bezier-refined", parent.id));
                }
                intervals.push([pair[0], pair[1]]);
            }
        }
        span[axis] = intervals
            .iter()
            .position(|domain| *domain == cell.domain[axis])
            .ok_or_else(|| format!("{} cell domain is not a knot span", parent.id))?;
    }
    Ok(span)
}

fn parent_control(parent: &NurbsVolume, span: [usize; 3], local: [usize; 3]) -> [Q; 4] {
    let at = std::array::from_fn(|axis| span[axis] * parent.degrees[axis] + local[axis]);
    parent.controls[index(parent.shape, at)].map(|value| Q::from_integer(value.into()))
}

fn projective_factor(source: &[Q; 4], target: &[Q; 4]) -> Option<Q> {
    if source[3].is_zero() || target[3].is_zero() {
        return None;
    }
    let factor = &target[3] / &source[3];
    (0..4)
        .all(|axis| &source[axis] * &factor == target[axis])
        .then_some(factor)
}

/// Copy the source face's exact terminal Bezier traces into the target's
/// persistent boundary row. Unsupported knot layouts and inconsistent global
/// gauges refuse before a new parent is returned.
pub(super) fn copy_face_trace(
    body: &NurbsBody,
    interface: &VolumeInterface,
    source_is_first: bool,
    source: &NurbsVolume,
    target: &NurbsVolume,
) -> Result<NurbsVolume, String> {
    let (source_region, target_region) = if source_is_first {
        (&interface.first, &interface.second)
    } else {
        (&interface.second, &interface.first)
    };
    if body
        .parent(&source_region.parent_id)
        .map_err(str::to_owned)?
        .id
        != source.id
        || body
            .parent(&target_region.parent_id)
            .map_err(str::to_owned)?
            .id
            != target.id
    {
        return Err("interface parent identity mismatch".into());
    }
    let axes = map_axes(
        source_is_first,
        interface.orientation,
        source_region,
        target_region,
    );
    let mut source = source.clone();
    for (source_axis_info, target_axis_info, _) in axes {
        let [source_axis, _] = source_axis_info;
        let [target_axis, _] = target_axis_info;
        let target_degree = target.degrees[target_axis];
        if source.degrees[source_axis] > target_degree {
            return Err(format!(
                "target interface degree {target_degree} is below source degree {} on mapped tangent axis {source_axis}",
                source.degrees[source_axis]
            ));
        }
        if source.degrees[source_axis] < target_degree {
            source = source
                .elevate_degree(source_axis, target_degree)
                .map_err(|error| format!("temporary source trace degree elevation: {error:?}"))?;
        }
    }
    let mut target = target.clone();
    for ([source_axis, source_tangent], [target_axis, target_tangent], reverse) in axes {
        let source_domain = source_region.domain[source_tangent];
        let target_domain = target_region.domain[target_tangent];
        // Restrict both traces to the same exact partition. The source copy
        // is temporary. Only target refinements persist in the edited body.
        refine_trace_axis(
            &mut source,
            source_axis,
            source_domain,
            &target.knots[target_axis],
            target_domain,
            reverse,
        )?;
        refine_trace_axis(
            &mut target,
            target_axis,
            target_domain,
            &source.knots[source_axis],
            source_domain,
            reverse,
        )?;
    }
    let source_cells = face_cells(&source, source_region)?;
    let target_cells = face_cells(&target, target_region)?;
    if source_cells.is_empty() || target_cells.is_empty() {
        return Err("interface has no extracted terminal face spans".into());
    }
    let mut matches = Vec::new();
    for source_cell in &source_cells {
        let mut target_domain = [[Ratio::zero(); 2]; 2];
        for (source_axis_info, target_axis_info, reverse) in axes.iter() {
            let [source_axis, source_tangent] = *source_axis_info;
            let [_, target_tangent] = *target_axis_info;
            target_domain[target_tangent] = mapped_interval(
                source_cell.domain[source_axis],
                source_region.domain[source_tangent],
                target_region.domain[target_tangent],
                *reverse,
            )?;
        }
        let mut matching = target_cells.iter().filter(|target_cell| {
            axes.iter().all(|(_, [target_axis, target_tangent], _)| {
                target_cell.domain[*target_axis] == target_domain[*target_tangent]
            })
        });
        let target_cell = matching
            .next()
            .ok_or_else(|| {
                format!(
                    "no target span matches source {} {:?} region {:?} (axis {}, upper {}) -> target {} {:?} region {:?} (axis {}, upper {}), source_is_first={source_is_first} orientation={:?}; target knots {:?}; target cells {:?}",
                    source.id,
                    source_cell.domain,
                    source_region.domain,
                    source_region.axis,
                    source_region.upper,
                    target.id,
                    target_domain,
                    target_region.domain,
                    target_region.axis,
                    target_region.upper,
                    interface.orientation,
                    target.knots,
                    target_cells.iter().map(|cell| cell.domain).collect::<Vec<_>>()
                )
            })?;
        if matching.next().is_some() {
            return Err("ambiguous support span for source terminal span".into());
        }
        matches.push((source_cell, target_cell));
    }
    if matches.len() != target_cells.len() {
        return Err("source and support terminal partitions differ".into());
    }

    let mut factor = None;
    let mut writes = BTreeMap::<usize, [Q; 4]>::new();
    for (source_cell, target_cell) in matches {
        let source_face_degree = source_cell.block.degrees;
        let target_face_degree = target_cell.block.degrees;
        let source_span = cell_span(&source, source_cell)?;
        for (source_axis_info, target_axis_info, _) in axes {
            let [source_axis, _] = source_axis_info;
            let [target_axis, _] = target_axis_info;
            if source_cell.block.degrees[source_axis] != target_cell.block.degrees[target_axis] {
                return Err(format!(
                    "source/support face degrees differ: source {} {:?} axis {} degree {}, target {} {:?} axis {} degree {}, source side axis {}/upper {}, target side axis {}/upper {}, orientation {:?}",
                    source.id,
                    source_cell.domain,
                    source_axis,
                    source_cell.block.degrees[source_axis],
                    target.id,
                    target_cell.domain,
                    target_axis,
                    target_cell.block.degrees[target_axis],
                    source_region.axis,
                    source_region.upper,
                    target_region.axis,
                    target_region.upper,
                    interface.orientation,
                ));
            }
        }
        let target_span = cell_span(&target, target_cell)?;
        let target_tangents = tangents(target_region.axis);
        for i in 0..=target_face_degree[target_tangents[0]] {
            for j in 0..=target_face_degree[target_tangents[1]] {
                let target_normal = if target_region.upper {
                    target_face_degree[target_region.axis]
                } else {
                    0
                };
                let mut target_local = [0; 3];
                target_local[target_region.axis] = target_normal;
                target_local[target_tangents[0]] = i;
                target_local[target_tangents[1]] = j;
                let mut source_local = [0; 3];
                source_local[source_region.axis] = if source_region.upper {
                    source_face_degree[source_region.axis]
                } else {
                    0
                };
                for ([source_axis, _], [target_axis, _], reverse) in axes {
                    let target_value = target_local[target_axis];
                    source_local[source_axis] = if reverse {
                        source_face_degree[source_axis] - target_value
                    } else {
                        target_value
                    };
                }
                let source_control = parent_control(&source, source_span, source_local);
                let target_control = parent_control(&target, target_span, target_local);
                if let Some(candidate) = projective_factor(&source_control, &target_control) {
                    if factor.as_ref().is_some_and(|prior| prior != &candidate) {
                        return Err("unchanged boundary controls have inconsistent gauges".into());
                    }
                    factor = Some(candidate);
                }
                let target_global = std::array::from_fn(|axis| {
                    target_span[axis] * target.degrees[axis] + target_local[axis]
                });
                let target_index = index(target.shape, target_global);
                let scaled_source = source_control;
                if let Some(existing) = writes.get(&target_index) {
                    if existing != &scaled_source {
                        return Err("adjacent source spans disagree on shared row".into());
                    }
                } else {
                    writes.insert(target_index, scaled_source);
                }
            }
        }
    }
    let factor =
        factor.ok_or_else(|| "no unchanged boundary control fixes the face gauge".to_owned())?;
    let mut controls = target
        .controls
        .iter()
        .map(|h| h.map(|value| Q::from_integer(value.into())))
        .collect::<Vec<_>>();
    for (index, value) in writes {
        controls[index] = value.map(|component| component * &factor);
    }
    target
        .replace_controls_exact(&controls)
        .map_err(|error| format!("support terminal row encoding: {error:?}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ratio(numerator: i128, denominator: i128) -> Ratio {
        Ratio::new(numerator, denominator).unwrap()
    }

    fn parent(id: &str, degrees: [usize; 3], normal: usize, target: bool) -> NurbsVolume {
        let shape = degrees.map(|degree| degree + 1);
        let controls = (0..shape[0])
            .flat_map(|i| {
                (0..shape[1]).flat_map(move |j| {
                    (0..shape[2]).map(move |k| {
                        let at = [i, j, k];
                        let weight = if target && degrees[0] == 3 { 3 } else { 1 };
                        let mut point = [0_i64; 3];
                        for axis in 0..3 {
                            if target && axis == normal {
                                point[axis] = 2 * weight + at[axis] as i64 * weight;
                            } else if target && axis == 0 && degrees[0] == 3 {
                                point[axis] = 2 * at[axis] as i64;
                            } else if target && axis == 2 && normal == 1 {
                                point[axis] = (2 - at[axis] as i64) * weight;
                            } else {
                                point[axis] = at[axis] as i64 * weight;
                            }
                        }
                        [point[0], point[1], point[2], weight]
                    })
                })
            })
            .collect();
        let knots = std::array::from_fn(|axis| {
            [
                vec![ratio(0, 1); degrees[axis] + 1],
                vec![ratio(1, 1); degrees[axis] + 1],
            ]
            .concat()
        });
        NurbsVolume {
            id: id.into(),
            degrees,
            knots,
            shape,
            controls,
        }
    }

    fn transfer_for(normal: usize, orientation: Orientation) {
        let source = parent("source", [2, 2, 2], normal, false);
        let target = parent("target", [3, 2, 2], normal, true);
        let region = |parent: &NurbsVolume, axis, upper| BoundaryRegion {
            parent_id: parent.id.clone(),
            axis,
            upper,
            domain: [[ratio(0, 1), ratio(1, 1)]; 2],
        };
        let interface = VolumeInterface {
            first: region(&source, normal, true),
            second: region(&target, normal, false),
            orientation,
        };
        let body = NurbsBody {
            parents: vec![source.clone(), target.clone()],
            interfaces: vec![interface.clone()],
            boundary_regions: Vec::new(),
            embedded_edges: Vec::new(),
        };
        let edited = copy_face_trace(&body, &interface, true, &source, &target).unwrap();
        assert!(
            edited
                .controls
                .iter()
                .zip(&target.controls)
                .all(|(edited, original)| {
                    (0..4).all(|axis| edited[axis] * original[3] == original[axis] * edited[3])
                }),
            "an already matching trace must preserve every projective control"
        );
        interface.compare(&source, &edited).unwrap();
    }

    #[test]
    fn trace_transfer_refines_both_partitions_under_all_orientations() {
        let mut seed = 0x7d34_u32;
        for swap in [false, true] {
            for flip_first in [false, true] {
                for flip_second in [false, true] {
                    let orientation = Orientation {
                        swap,
                        flip_first,
                        flip_second,
                    };
                    for source_is_first in [false, true] {
                        for _ in 0..4 {
                            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                            assert_refined_trace(orientation, source_is_first, seed);
                        }
                    }
                }
            }
        }
    }

    fn assert_refined_trace(orientation: Orientation, source_is_first: bool, seed: u32) {
        let first_knot = ratio(1, i128::from(3 + 2 * (seed % 5)));
        let second_knot = ratio(1, i128::from(4 + 2 * ((seed >> 8) % 5)));
        let mut first = parent("first", [2; 3], 0, false);
        let second_axis = if orientation.swap { 2 } else { 1 };
        let mut second = parent("second", [2; 3], 0, true);
        for control in &mut second.controls {
            let [x, mut y, mut z, w] = *control;
            if orientation.swap {
                std::mem::swap(&mut y, &mut z);
            }
            if orientation.flip_first {
                y = 2 * w - y;
            }
            if orientation.flip_second {
                z = 2 * w - z;
            }
            *control = [x, y, z, w];
        }
        // Apply the same rigid coordinate permutation, translation and
        // uniform scale to the two exact maps before varying their bases.
        let scale = i64::from(1 + seed % 7);
        let offset = i64::from((seed >> 15) % 29);
        for control in first.controls.iter_mut().chain(&mut second.controls) {
            let [x, y, z, w] = *control;
            *control = [z * scale + offset * w, x * scale, y * scale, w];
        }
        let first = first.insert_knot(1, first_knot, 1).unwrap();
        let second = second.insert_knot(second_axis, second_knot, 1).unwrap();
        let region = |parent: &NurbsVolume, upper| BoundaryRegion {
            parent_id: parent.id.clone(),
            axis: 0,
            upper,
            domain: [[ratio(0, 1), ratio(1, 1)]; 2],
        };
        let interface = VolumeInterface {
            first: region(&first, true),
            second: region(&second, false),
            orientation,
        };
        interface.compare(&first, &second).unwrap();
        let body = NurbsBody {
            parents: vec![first.clone(), second.clone()],
            interfaces: vec![interface.clone()],
            boundary_regions: Vec::new(),
            embedded_edges: Vec::new(),
        };
        let (source, target, target_axis, missing) = if source_is_first {
            (
                &first,
                &second,
                second_axis,
                if orientation.flip_first {
                    ratio(first_knot.denominator() - 1, first_knot.denominator())
                } else {
                    first_knot
                },
            )
        } else {
            (
                &second,
                &first,
                1,
                if orientation.flip_first {
                    ratio(second_knot.denominator() - 1, second_knot.denominator())
                } else {
                    second_knot
                },
            )
        };
        assert!(!target.knots[target_axis].contains(&missing));
        let edited = copy_face_trace(&body, &interface, source_is_first, source, target).unwrap();
        assert_eq!(
            edited.knots[target_axis]
                .iter()
                .filter(|&&knot| knot == missing)
                .count(),
            2
        );
        if source_is_first {
            interface.compare(source, &edited).unwrap();
        } else {
            interface.compare(&edited, source).unwrap();
        }
    }

    #[test]
    fn trace_transfer_indexes_anisotropic_degree_two_face_tangents() {
        transfer_for(
            0,
            Orientation {
                swap: false,
                flip_first: false,
                flip_second: false,
            },
        );
    }

    #[test]
    fn trace_transfer_maps_reversed_tangents_on_anisotropic_face() {
        transfer_for(
            1,
            Orientation {
                swap: false,
                flip_first: false,
                flip_second: true,
            },
        );
    }
}
