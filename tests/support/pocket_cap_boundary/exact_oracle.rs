//! Exact stored-profile volume oracle for the blind-pocket witness.

use super::*;
use num_bigint::BigInt;

fn binomial(n: usize, k: usize) -> BigInt {
    BigInt::from((0..k).fold(1usize, |value, index| value * (n - index) / (index + 1)))
}

fn bernstein_to_power(values: &[Q]) -> Vec<Q> {
    let degree = values.len() - 1;
    (0..=degree)
        .map(|power| {
            (0..=power).fold(Q::zero(), |sum, index| {
                let sign = if (power - index) % 2 == 0 { 1 } else { -1 };
                sum + &values[index]
                    * Q::from_integer(
                        BigInt::from(sign)
                            * binomial(degree, index)
                            * binomial(degree - index, power - index),
                    )
            })
        })
        .collect()
}

fn multiply_polynomials(left: &[Q], right: &[Q]) -> Vec<Q> {
    let mut product = vec![Q::zero(); left.len() + right.len() - 1];
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            product[i + j] += a * b;
        }
    }
    product
}

fn control_polynomial(curve: &OrientedCurve, coordinate: Option<usize>) -> Vec<Q> {
    let values = curve
        .poles
        .iter()
        .map(|pole| {
            coordinate.map_or_else(|| pole.weight.clone(), |axis| pole.numerator[axis].clone())
        })
        .collect::<Vec<_>>();
    bernstein_to_power(&values)
}

fn circle_identity(curve: &OrientedCurve, axes: [usize; 2], center: [&Q; 2], radius: &Q) -> bool {
    if curve.poles.len() != 3 || curve.poles.iter().any(|pole| pole.weight <= Q::zero()) {
        return false;
    }
    let weight = control_polynomial(curve, None);
    let x = control_polynomial(curve, Some(axes[0]));
    let y = control_polynomial(curve, Some(axes[1]));
    let x = x
        .iter()
        .zip(&weight)
        .map(|(x, w)| x - center[0] * w)
        .collect::<Vec<_>>();
    let y = y
        .iter()
        .zip(&weight)
        .map(|(y, w)| y - center[1] * w)
        .collect::<Vec<_>>();
    let xx = multiply_polynomials(&x, &x);
    let yy = multiply_polynomials(&y, &y);
    let ww = multiply_polynomials(&weight, &weight);
    (0..xx.len()).all(|i| &xx[i] + &yy[i] == radius * radius * &ww[i])
}

fn derivative_numerator(curve: &OrientedCurve, axis: usize) -> Vec<Q> {
    let coordinate = control_polynomial(curve, Some(axis));
    let weight = control_polynomial(curve, None);
    let derivative = |values: &[Q]| {
        values
            .iter()
            .enumerate()
            .skip(1)
            .map(|(degree, value)| value * Q::from_integer(degree.into()))
            .collect::<Vec<_>>()
    };
    let first = multiply_polynomials(&derivative(&coordinate), &weight);
    let second = multiply_polynomials(&coordinate, &derivative(&weight));
    first.iter().zip(second).map(|(a, b)| a - b).collect()
}

fn power_to_bernstein(power: &[Q]) -> Vec<Q> {
    let degree = power.len() - 1;
    (0..=degree)
        .map(|i| {
            (0..=i).fold(Q::zero(), |sum, k| {
                sum + &power[k] * Q::new(binomial(i, k), binomial(degree, k))
            })
        })
        .collect()
}

fn assert_monotone(curve: &OrientedCurve, axis: usize, increasing: bool) -> Result<(), String> {
    let derivative = derivative_numerator(curve, axis);
    let bernstein = power_to_bernstein(&derivative);
    let valid = if increasing {
        bernstein.iter().all(|value| value >= &Q::zero())
            && bernstein.iter().any(|value| value > &Q::zero())
    } else {
        bernstein.iter().all(|value| value <= &Q::zero())
            && bernstein.iter().any(|value| value < &Q::zero())
    };
    valid
        .then_some(())
        .ok_or_else(|| format!("curve is not certified monotone on axis {axis}: {bernstein:?}"))
}

fn curve_endpoint(curve: &OrientedCurve, last: bool, axes: [usize; 2]) -> [Q; 2] {
    let pole = if last {
        curve.poles.last().unwrap()
    } else {
        curve.poles.first().unwrap()
    };
    std::array::from_fn(|i| &pole.numerator[axes[i]] / &pole.weight)
}

fn prismatic_axis(
    parent: &solidcraft_trivariate::nurbs_volume::NurbsVolume,
    axis: usize,
    height: &Q,
) -> Result<(), String> {
    if parent.degrees[axis] != 1 || parent.shape[axis] != 2 {
        return Err(format!(
            "fold parent is not a single linear extrusion span on axis {axis}"
        ));
    }
    let mut reference_delta: Option<[Q; 3]> = None;
    let mut reference_weight_ratio: Option<Q> = None;
    for a in 0..parent.shape[0] {
        for b in 0..parent.shape[1] {
            for c in 0..parent.shape[2] {
                let index = [a, b, c];
                if index[axis] != 0 {
                    continue;
                }
                let mut upper = index;
                upper[axis] = 1;
                let flat =
                    |at: [usize; 3]| (at[0] * parent.shape[1] + at[1]) * parent.shape[2] + at[2];
                let lower = parent.controls[flat(index)];
                let higher = parent.controls[flat(upper)];
                let w0 = Q::from_integer(lower[3].into());
                let w1 = Q::from_integer(higher[3].into());
                let ratio = &w1 / &w0;
                if reference_weight_ratio
                    .as_ref()
                    .is_some_and(|expected| expected != &ratio)
                {
                    return Err("extrusion control weights are not a common axial gauge".into());
                }
                reference_weight_ratio.get_or_insert(ratio);
                let delta = std::array::from_fn(|coordinate| {
                    Q::new(higher[coordinate].into(), higher[3].into())
                        - Q::new(lower[coordinate].into(), lower[3].into())
                });
                if reference_delta
                    .as_ref()
                    .is_some_and(|expected| expected != &delta)
                {
                    return Err(
                        "fold parent controls do not form a constant translation prism".into(),
                    );
                }
                reference_delta.get_or_insert(delta);
            }
        }
    }
    let delta = reference_delta.ok_or("empty extrusion parent")?;
    let length2 = delta
        .iter()
        .fold(Q::zero(), |sum, value| sum + value * value);
    if length2 != height * height {
        return Err(format!(
            "stored fold extrusion length squared {length2} differs from {height}^2"
        ));
    }
    Ok(())
}

fn atan_inverse_interval(denominator: i64, terms: usize) -> (Q, Q) {
    let d = Q::from_integer(denominator.into());
    let mut sum = Q::zero();
    for k in 0..terms {
        let power = d.pow((2 * k + 1) as i32);
        let term = Q::new(BigInt::one(), BigInt::from((2 * k + 1) as i64)) / power;
        sum += if k % 2 == 0 { term } else { -term };
    }
    let k = terms;
    let next = Q::new(
        BigInt::one(),
        BigInt::from((2 * k + 1) as i64) * BigInt::from(denominator).pow((2 * k + 1) as u32),
    );
    if terms % 2 == 0 {
        (sum.clone(), sum + next)
    } else {
        (sum.clone() - next, sum)
    }
}

fn pi_interval() -> (Q, Q) {
    let (a0, a1) = atan_inverse_interval(5, 16);
    let (b0, b1) = atan_inverse_interval(239, 5);
    (
        Q::from_integer(16.into()) * a0 - Q::from_integer(4.into()) * b1,
        Q::from_integer(16.into()) * a1 - Q::from_integer(4.into()) * b0,
    )
}

fn common_basis_source(
    source: &solidcraft_trivariate::nurbs_volume::NurbsVolume,
    target: &solidcraft_trivariate::nurbs_volume::NurbsVolume,
) -> Result<solidcraft_trivariate::nurbs_volume::NurbsVolume, String> {
    let mut aligned = source.clone();
    for axis in 0..3 {
        if aligned.degrees[axis] > target.degrees[axis] {
            return Err(format!(
                "source fold degree exceeds target degree on axis {axis}"
            ));
        }
        if aligned.degrees[axis] < target.degrees[axis] {
            aligned = aligned
                .elevate_degree(axis, target.degrees[axis])
                .map_err(|error| format!("exact source degree elevation: {error:?}"))?;
        }
        let interior = target.knots[axis]
            .iter()
            .copied()
            .filter(|knot| {
                knot.cmp_value(&target.knots[axis][target.degrees[axis]])
                    .is_gt()
                    && knot
                        .cmp_value(&target.knots[axis][target.shape[axis]])
                        .is_lt()
            })
            .collect::<std::collections::BTreeSet<_>>();
        for knot in interior {
            let target_multiplicity = target.knots[axis]
                .iter()
                .filter(|value| **value == knot)
                .count();
            let source_multiplicity = aligned.knots[axis]
                .iter()
                .filter(|value| **value == knot)
                .count();
            if source_multiplicity > target_multiplicity {
                return Err(format!(
                    "source has excess knot multiplicity on axis {axis} at {knot:?}"
                ));
            }
            if source_multiplicity < target_multiplicity {
                aligned = aligned
                    .insert_knot(axis, knot, target_multiplicity)
                    .map_err(|error| format!("exact source knot insertion: {error:?}"))?;
            }
        }
    }
    if aligned.knots != target.knots || aligned.degrees != target.degrees {
        return Err("source and target parent bases do not align exactly".into());
    }
    Ok(aligned)
}

fn same_endpoint(first: &[Q; 2], second: &[Q; 2]) -> bool {
    first == second
}

fn point_on_line_segment(point: &[Q; 2], start: &[Q; 2], end: &[Q; 2]) -> bool {
    let dx = &end[0] - &start[0];
    let dy = &end[1] - &start[1];
    let px = &point[0] - &start[0];
    let py = &point[1] - &start[1];
    &dx * &py == &dy * &px
        && if !dx.is_zero() {
            if start[0] <= end[0] {
                point[0] >= start[0] && point[0] <= end[0]
            } else {
                point[0] >= end[0] && point[0] <= start[0]
            }
        } else if start[1] <= end[1] {
            point[1] >= start[1] && point[1] <= end[1]
        } else {
            point[1] >= end[1] && point[1] <= start[1]
        }
}

fn line_segment_curve(
    template: &OrientedCurve,
    start: &[Q; 2],
    end: &[Q; 2],
    axes: [usize; 2],
) -> OrientedCurve {
    let make_pole = |point: &[Q; 2]| {
        let mut numerator = [Q::zero(), Q::zero(), Q::zero()];
        numerator[axes[0]] = point[0].clone();
        numerator[axes[1]] = point[1].clone();
        HomogeneousPoint {
            numerator,
            weight: Q::one(),
        }
    };
    OrientedCurve {
        poles: vec![make_pole(start), make_pole(end)],
        parent_id: template.parent_id.clone(),
        domain: template.domain,
        upper: template.upper,
        edge_index: template.edge_index,
    }
}

/// Common-refines line co-edges at every exact endpoint from either boundary.
/// The returned spans are temporary test-oracle pieces; no model parent is split.
fn split_line_overlay(
    source: &[OrientedCurve],
    target: &[OrientedCurve],
    axes: [usize; 2],
) -> Result<(Vec<OrientedCurve>, Vec<OrientedCurve>), String> {
    let source_lines = source
        .iter()
        .filter(|curve| is_line_in_axes(curve, axes))
        .collect::<Vec<_>>();
    let target_lines = target
        .iter()
        .filter(|curve| is_line_in_axes(curve, axes))
        .collect::<Vec<_>>();
    let endpoints = source_lines
        .iter()
        .chain(&target_lines)
        .flat_map(|curve| {
            [
                curve_endpoint(curve, false, axes),
                curve_endpoint(curve, true, axes),
            ]
        })
        .collect::<Vec<_>>();
    let split = |curves: &[&OrientedCurve]| -> Result<Vec<OrientedCurve>, String> {
        let mut result = Vec::new();
        for curve in curves {
            let first = curve_endpoint(curve, false, axes);
            let last = curve_endpoint(curve, true, axes);
            let varying_axis = if first[0] != last[0] {
                axes[0]
            } else {
                axes[1]
            };
            let increasing = last[usize::from(varying_axis == axes[1])]
                > first[usize::from(varying_axis == axes[1])];
            assert_monotone(curve, varying_axis, increasing)?;
            let mut points = endpoints
                .iter()
                .filter(|point| point_on_line_segment(point, &first, &last))
                .cloned()
                .collect::<Vec<_>>();
            points.sort_by(|a, b| {
                let coordinate = usize::from(varying_axis == axes[1]);
                a[coordinate].cmp(&b[coordinate])
            });
            points.dedup();
            if !increasing {
                points.reverse();
            }
            for pair in points.windows(2) {
                if pair[0] != pair[1] {
                    result.push(line_segment_curve(curve, &pair[0], &pair[1], axes));
                }
            }
        }
        Ok(result)
    };
    Ok((split(&source_lines)?, split(&target_lines)?))
}

fn cancel_common_boundary_curves(
    source: &[OrientedCurve],
    target: &[OrientedCurve],
    axes: [usize; 2],
) -> Result<(Vec<OrientedCurve>, Vec<OrientedCurve>), String> {
    let source_curves = source
        .iter()
        .filter(|curve| !is_line_in_axes(curve, axes))
        .collect::<Vec<_>>();
    let target_curves = target
        .iter()
        .filter(|curve| !is_line_in_axes(curve, axes))
        .collect::<Vec<_>>();
    let mut source_residual = source_curves
        .iter()
        .filter(|curve| {
            !target_curves
                .iter()
                .any(|other| same_curve_up_to_orientation(curve, other))
        })
        .map(|curve| (*curve).clone())
        .collect::<Vec<_>>();
    let mut target_residual = target_curves
        .iter()
        .filter(|curve| {
            !source_curves
                .iter()
                .any(|other| same_curve_up_to_orientation(curve, other))
        })
        .map(|curve| (*curve).clone())
        .collect::<Vec<_>>();
    let (source_lines, target_lines) = split_line_overlay(source, target, axes)?;
    let same_segment = |a: &OrientedCurve, b: &OrientedCurve| {
        let a0 = curve_endpoint(a, false, axes);
        let a1 = curve_endpoint(a, true, axes);
        let b0 = curve_endpoint(b, false, axes);
        let b1 = curve_endpoint(b, true, axes);
        (a0 == b0 && a1 == b1) || (a0 == b1 && a1 == b0)
    };
    source_residual.extend(
        source_lines
            .iter()
            .filter(|line| !target_lines.iter().any(|other| same_segment(line, other)))
            .cloned(),
    );
    target_residual.extend(
        target_lines
            .iter()
            .filter(|line| !source_lines.iter().any(|other| same_segment(line, other)))
            .cloned(),
    );
    Ok((source_residual, target_residual))
}

/// Exact signed material change inferred from the two stored prismatic
/// sections. Green's theorem reduces each straight boundary to its endpoints.
pub(crate) fn stored_chamfer_volume(
    source: &NurbsBody,
    candidate: &NurbsBody,
    parent_id: &str,
    axial_axis: usize,
    height: &Q,
) -> Result<Q, String> {
    let axes = tangents(axial_axis);
    let area = |body: &NurbsBody| -> Result<Q, String> {
        prismatic_axis(body.parent(parent_id)?, axial_axis, height)?;
        let curves =
            cancel_internal_edges(face_curves_on_axis(body, parent_id, axial_axis, false)?)?;
        let mut double_area = Q::zero();
        for curve in curves {
            if !is_line_in_axes(&curve, axes) {
                return Err("chamfer section contains a nonstraight exposed boundary".into());
            }
            let [x0, y0] = curve_endpoint(&curve, false, axes);
            let [x1, y1] = curve_endpoint(&curve, true, axes);
            double_area += x0 * y1 - x1 * y0;
        }
        Ok(double_area.abs() / Q::from_integer(2.into()))
    };
    Ok((area(candidate)? - area(source)?) * height)
}

/// Independent analytic volume oracle for a stored orthogonal blind-pocket
/// fillet. It reads the real fold-parent cap, proves an exact quarter-circle
/// replacement of two orthogonal source segments, and verifies prismaticity.
pub(crate) fn stored_fillet_volume_oracle(
    source: &NurbsBody,
    candidate: &NurbsBody,
    parent_id: &str,
    axial_axis: usize,
    radius: &Q,
    height: &Q,
) -> Result<(Q, Q), String> {
    let source_parent = source.parent(parent_id).map_err(str::to_owned)?;
    let target_parent = candidate.parent(parent_id).map_err(str::to_owned)?;
    prismatic_axis(source_parent, axial_axis, height)?;
    prismatic_axis(target_parent, axial_axis, height)?;

    let aligned_source = common_basis_source(source_parent, target_parent)?;
    let mut source_view = source.clone();
    let index = source_view
        .parents
        .iter()
        .position(|parent| parent.id == parent_id)
        .ok_or("source fold parent disappeared")?;
    source_view.parents[index] = aligned_source;

    let axes = tangents(axial_axis);
    let source_curves = cancel_internal_edges(face_curves_on_axis(
        &source_view,
        parent_id,
        axial_axis,
        false,
    )?)?;
    let target_curves = cancel_internal_edges(face_curves_on_axis(
        candidate, parent_id, axial_axis, false,
    )?)?;
    let (source_changed, target_changed) =
        cancel_common_boundary_curves(&source_curves, &target_curves, axes)?;
    let target_arcs = target_changed
        .iter()
        .filter(|curve| !is_line_in_axes(curve, axes))
        .cloned()
        .collect::<Vec<_>>();
    let target_lines = target_changed
        .iter()
        .filter(|curve| is_line_in_axes(curve, axes))
        .cloned()
        .collect::<Vec<_>>();
    if source_changed.is_empty()
        || source_changed
            .iter()
            .any(|curve| !is_line_in_axes(curve, axes))
        || target_arcs.is_empty()
    {
        return Err(format!(
            "expected source line rails and a target line/conic profile, got {} source residual lines, {} target residual lines, {} target conic spans",
            source_changed.len(), target_lines.len(), target_arcs.len()
        ));
    }
    let mut arc_vertices = std::collections::BTreeMap::<[Q; 2], usize>::new();
    for curve in &target_arcs {
        *arc_vertices
            .entry(curve_endpoint(curve, false, axes))
            .or_default() += 1;
        *arc_vertices
            .entry(curve_endpoint(curve, true, axes))
            .or_default() += 1;
    }
    let contacts = arc_vertices
        .iter()
        .filter_map(|(point, count)| (*count == 1).then_some(point.clone()))
        .collect::<Vec<_>>();
    if contacts.len() != 2
        || arc_vertices
            .iter()
            .any(|(_, count)| !matches!(count, 1 | 2))
        || arc_vertices.values().filter(|count| **count == 1).count() != 2
    {
        return Err("stored circular spans do not form one open arc chain".into());
    }

    let mut sharp_corner = None;
    let mut rail_contacts = None;
    for (i, first) in source_changed.iter().enumerate() {
        let a = [
            curve_endpoint(first, false, axes),
            curve_endpoint(first, true, axes),
        ];
        for second in source_changed.iter().skip(i + 1) {
            let b = [
                curve_endpoint(second, false, axes),
                curve_endpoint(second, true, axes),
            ];
            for corner in &a {
                for other_corner in &b {
                    if !same_endpoint(corner, other_corner) {
                        continue;
                    }
                    let contact_a = if same_endpoint(&a[0], corner) {
                        &a[1]
                    } else {
                        &a[0]
                    };
                    let contact_b = if same_endpoint(&b[0], corner) {
                        &b[1]
                    } else {
                        &b[0]
                    };
                    let matches_contacts = contacts.iter().all(|contact| {
                        same_endpoint(contact, contact_a) || same_endpoint(contact, contact_b)
                    }) && contacts
                        .iter()
                        .any(|contact| same_endpoint(contact, contact_a))
                        && contacts
                            .iter()
                            .any(|contact| same_endpoint(contact, contact_b));
                    if !matches_contacts {
                        continue;
                    }
                    let va = [&contact_a[0] - &corner[0], &contact_a[1] - &corner[1]];
                    let vb = [&contact_b[0] - &corner[0], &contact_b[1] - &corner[1]];
                    let len_a = &va[0] * &va[0] + &va[1] * &va[1];
                    let len_b = &vb[0] * &vb[0] + &vb[1] * &vb[1];
                    let dot = &va[0] * &vb[0] + &va[1] * &vb[1];
                    if len_a == radius * radius && len_b == radius * radius && dot.is_zero() {
                        sharp_corner = Some(corner.clone());
                        rail_contacts = Some((contact_a.clone(), contact_b.clone()));
                    }
                }
            }
        }
    }
    let common = sharp_corner
        .ok_or("no two source line spans meet at the corner and requested arc contacts")?;
    let (contact_a, contact_b) =
        rail_contacts.ok_or("source radius contacts were not identified")?;
    let source_tails = source_changed
        .iter()
        .filter(|curve| {
            let ends = [
                curve_endpoint(curve, false, axes),
                curve_endpoint(curve, true, axes),
            ];
            !(ends.iter().any(|point| same_endpoint(point, &common))
                && ends.iter().any(|point| {
                    same_endpoint(point, &contact_a) || same_endpoint(point, &contact_b)
                }))
        })
        .collect::<Vec<_>>();
    for target_line in &target_lines {
        let target_ends = [
            curve_endpoint(target_line, false, axes),
            curve_endpoint(target_line, true, axes),
        ];
        if !source_tails.iter().any(|source_line| {
            let source_ends = [
                curve_endpoint(source_line, false, axes),
                curve_endpoint(source_line, true, axes),
            ];
            (same_endpoint(&target_ends[0], &source_ends[0])
                && same_endpoint(&target_ends[1], &source_ends[1]))
                || (same_endpoint(&target_ends[0], &source_ends[1])
                    && same_endpoint(&target_ends[1], &source_ends[0]))
        }) {
            return Err("a straight profile tail changed its geometric endpoints".into());
        }
    }
    let vectors = [&contact_a, &contact_b]
        .iter()
        .map(|contact| [&contact[0] - &common[0], &contact[1] - &common[1]])
        .collect::<Vec<_>>();
    let length2 = |vector: &[Q; 2]| &vector[0] * &vector[0] + &vector[1] * &vector[1];
    if length2(&vectors[0]) != radius * radius
        || length2(&vectors[1]) != radius * radius
        || &vectors[0][0] * &vectors[1][0] + &vectors[0][1] * &vectors[1][1] != Q::zero()
    {
        return Err("source rails do not form the requested orthogonal radius square".into());
    }

    let center = [
        &common[0] + &vectors[0][0] + &vectors[1][0],
        &common[1] + &vectors[0][1] + &vectors[1][1],
    ];
    if target_arcs
        .iter()
        .any(|curve| !circle_identity(curve, axes, [&center[0], &center[1]], radius))
    {
        return Err(
            "stored target profile is not exactly on the rail-derived quarter-circle".into(),
        );
    }
    if target_arcs.iter().any(|curve| {
        let first = curve_endpoint(curve, false, axes);
        let last = curve_endpoint(curve, true, axes);
        let dx = last[0].cmp(&first[0]);
        let dy = last[1].cmp(&first[1]);
        let x_increasing = dx.is_gt();
        let y_increasing = dy.is_gt();
        let x_nonconstant = !dx.is_eq();
        let y_nonconstant = !dy.is_eq();
        (x_nonconstant && assert_monotone(curve, axes[0], x_increasing).is_err())
            || (y_nonconstant && assert_monotone(curve, axes[1], y_increasing).is_err())
    }) {
        return Err("stored quarter-circle controls are not monotonically oriented".into());
    }
    if contacts
        .iter()
        .any(|contact| arc_vertices.get(contact) != Some(&1))
        || arc_vertices.iter().any(|(point, count)| {
            if contacts.iter().any(|contact| contact == point) {
                *count != 1
            } else {
                *count != 2
            }
        })
    {
        return Err("stored circular spans do not form one endpoint-to-endpoint chain".into());
    }

    let (pi_lower, pi_upper) = pi_interval();
    let factor = radius * radius * height;
    let lower = &factor * (Q::one() - pi_upper / Q::from_integer(4.into()));
    let upper = factor * (Q::one() - pi_lower / Q::from_integer(4.into()));
    if upper.clone() - lower.clone() >= Q::new(1.into(), BigInt::from(1_000_000_000_000_000_000i64))
    {
        return Err("analytic pi interval is too wide".into());
    }
    Ok((lower, upper))
}

#[cfg(test)]
mod line_overlay_tests {
    use super::*;

    fn line(start: [i64; 2], end: [i64; 2]) -> OrientedCurve {
        let q = |value: i64| Q::from_integer(value.into());
        let template = OrientedCurve {
            poles: Vec::new(),
            parent_id: "test".into(),
            domain: [[Ratio::zero(), Ratio::one()]; 3],
            upper: true,
            edge_index: 0,
        };
        line_segment_curve(
            &template,
            &[q(start[0]), q(start[1])],
            &[q(end[0]), q(end[1])],
            [0, 1],
        )
    }

    #[test]
    fn exact_line_overlay_splits_interior_contacts_and_ignores_orientation() {
        let source = vec![line([0, 0], [4, 0])];
        for target in [line([1, 0], [3, 0]), line([3, 0], [1, 0])] {
            let (source_residual, target_residual) =
                cancel_common_boundary_curves(&source, &[target], [0, 1]).unwrap();
            assert_eq!(source_residual.len(), 2);
            assert!(target_residual.is_empty());
            let endpoints = source_residual
                .iter()
                .map(|curve| {
                    [
                        curve_endpoint(curve, false, [0, 1]),
                        curve_endpoint(curve, true, [0, 1]),
                    ]
                })
                .collect::<Vec<_>>();
            let normalized = endpoints
                .iter()
                .map(|edge| {
                    let mut edge = edge.clone();
                    edge.sort();
                    edge
                })
                .collect::<Vec<_>>();
            assert!(normalized.contains(&[
                [Q::from_integer(0.into()), Q::zero()],
                [Q::from_integer(1.into()), Q::zero()]
            ]));
            assert!(normalized.contains(&[
                [Q::from_integer(3.into()), Q::zero()],
                [Q::from_integer(4.into()), Q::zero()]
            ]));
        }
    }
}
