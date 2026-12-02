//! Exact oriented boundary of the horizontal section below a pocket floor.
//! This is a focused test oracle for the rectangular blind-pocket witness.

use num_rational::BigRational as Q;
use num_traits::{One, Signed, Zero};
use solidcraft_trivariate::{
    constraint_system::Ratio, nurbs_body::NurbsBody, nurbs_volume::BezierCellView,
};

#[path = "pocket_cap_boundary/exact_oracle.rs"]
mod exact_oracle;
pub(crate) use exact_oracle::{stored_chamfer_volume, stored_fillet_volume_oracle};

#[derive(Clone)]
struct HomogeneousPoint {
    numerator: [Q; 3],
    weight: Q,
}

fn pole(control: [i64; 4]) -> HomogeneousPoint {
    HomogeneousPoint {
        numerator: std::array::from_fn(|axis| Q::from_integer(control[axis].into())),
        weight: Q::from_integer(control[3].into()),
    }
}

#[derive(Clone)]
pub(super) struct OrientedCurve {
    poles: Vec<HomogeneousPoint>,
    parent_id: String,
    domain: [[Ratio; 2]; 3],
    upper: bool,
    edge_index: usize,
}

fn reverse(curve: &OrientedCurve) -> OrientedCurve {
    OrientedCurve {
        poles: curve.poles.iter().cloned().rev().collect(),
        parent_id: curve.parent_id.clone(),
        domain: curve.domain,
        upper: curve.upper,
        edge_index: curve.edge_index,
    }
}

fn same_curve(first: &OrientedCurve, second: &OrientedCurve) -> bool {
    if first.poles.len() != second.poles.len() || first.poles.is_empty() {
        return false;
    }
    let a0 = &first.poles[0].weight;
    let b0 = &second.poles[0].weight;
    first.poles.iter().zip(&second.poles).all(|(a, b)| {
        a.numerator
            .iter()
            .zip(&b.numerator)
            .all(|(x, y)| x * b0 == y * a0)
            && &a.weight * b0 == &b.weight * a0
    })
}

fn is_line(curve: &OrientedCurve) -> bool {
    let Some(first) = curve.poles.first() else {
        return false;
    };
    let Some(last) = curve.poles.last() else {
        return false;
    };
    let dx = &last.numerator[0] * &first.weight - &first.numerator[0] * &last.weight;
    let dy = &last.numerator[1] * &first.weight - &first.numerator[1] * &last.weight;
    curve.poles.iter().all(|pole| {
        let px = &pole.numerator[0] * &first.weight - &first.numerator[0] * &pole.weight;
        let py = &pole.numerator[1] * &first.weight - &first.numerator[1] * &pole.weight;
        &dx * py == &dy * px
    })
}

/// Extracts the boundary Bezier curves of a complete horizontal parent face.
/// The returned curves retain their exact homogeneous controls and knot-span
/// domains, so a caller can compare the edge inherited by a pocket floor with
/// the same edge on the edited fold without sampling.
pub(super) fn horizontal_face_curves(
    body: &NurbsBody,
    parent_id: &str,
    upper: bool,
) -> Result<Vec<OrientedCurve>, String> {
    face_curves_on_axis(body, parent_id, 2, upper)
}

pub(super) fn face_curves_on_axis(
    body: &NurbsBody,
    parent_id: &str,
    axis: usize,
    upper: bool,
) -> Result<Vec<OrientedCurve>, String> {
    let parent = body.parent(parent_id).map_err(str::to_owned)?;
    let fixed = if upper {
        parent.knots[axis][parent.shape[axis]]
    } else {
        parent.knots[axis][parent.degrees[axis]]
    };
    let cells = parent
        .extract_bezier()
        .map_err(|error| format!("{} extraction: {error:?}", parent.id))?;
    let mut curves = Vec::new();
    for cell in cells
        .iter()
        .filter(|cell| cell.domain[axis][usize::from(upper)] == fixed)
    {
        curves.extend(face_edges(cell, axis, upper));
    }
    Ok(curves)
}

pub(super) fn same_curve_up_to_orientation(first: &OrientedCurve, second: &OrientedCurve) -> bool {
    same_curve(first, second) || same_curve(first, &reverse(second))
}

pub(super) fn is_curved(curve: &OrientedCurve) -> bool {
    !is_line(curve)
}

fn zero_length(curve: &OrientedCurve) -> bool {
    curve.poles.first().is_some_and(|first| {
        curve.poles.iter().all(|other| {
            &first.numerator[0] * &other.weight == &other.numerator[0] * &first.weight
                && &first.numerator[1] * &other.weight == &other.numerator[1] * &first.weight
                && &first.numerator[2] * &other.weight == &other.numerator[2] * &first.weight
        })
    })
}

fn cancel_internal_edges(mut edges: Vec<OrientedCurve>) -> Result<Vec<OrientedCurve>, String> {
    let mut boundary = Vec::new();
    while let Some(edge) = edges.pop() {
        if zero_length(&edge) {
            continue;
        }
        if let Some(index) = edges
            .iter()
            .position(|candidate| same_curve(candidate, &reverse(&edge)))
        {
            edges.swap_remove(index);
        } else if edges.iter().any(|candidate| same_curve(candidate, &edge)) {
            return Err(format!(
                "cap co-edges have the same orientation: {} {:?} edge {}",
                edge.parent_id, edge.domain, edge.edge_index
            ));
        } else {
            boundary.push(edge);
        }
    }
    Ok(boundary)
}

fn is_line_in_axes(curve: &OrientedCurve, axes: [usize; 2]) -> bool {
    let Some(first) = curve.poles.first() else {
        return false;
    };
    let Some(last) = curve.poles.last() else {
        return false;
    };
    let dx = &last.numerator[axes[0]] * &first.weight - &first.numerator[axes[0]] * &last.weight;
    let dy = &last.numerator[axes[1]] * &first.weight - &first.numerator[axes[1]] * &last.weight;
    curve.poles.iter().all(|pole| {
        let px =
            &pole.numerator[axes[0]] * &first.weight - &first.numerator[axes[0]] * &pole.weight;
        let py =
            &pole.numerator[axes[1]] * &first.weight - &first.numerator[axes[1]] * &pole.weight;
        &dx * py == &dy * px
    })
}

fn tangents(axis: usize) -> [usize; 2] {
    match axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn face_edges(cell: &BezierCellView, axis: usize, upper: bool) -> Vec<OrientedCurve> {
    let degree = cell.block.degrees;
    let fixed = if upper { degree[axis] } else { 0 };
    let [a, b] = tangents(axis);
    let index = |i: usize, j: usize| {
        let mut at = [0; 3];
        at[axis] = fixed;
        at[a] = i;
        at[b] = j;
        (at[0] * (degree[1] + 1) + at[1]) * (degree[2] + 1) + at[2]
    };
    let raw = [
        (0..=degree[a]).map(|i| (i, 0)).collect::<Vec<_>>(),
        (0..=degree[b]).map(|j| (degree[a], j)).collect(),
        (0..=degree[a]).rev().map(|i| (i, degree[b])).collect(),
        (0..=degree[b]).rev().map(|j| (0, j)).collect(),
    ];
    raw.into_iter()
        .enumerate()
        .map(|(edge_index, indices)| {
            let curve = OrientedCurve {
                poles: indices
                    .into_iter()
                    .map(|(i, j)| pole(cell.block.controls[index(i, j)]))
                    .collect(),
                parent_id: cell.parent_id.clone(),
                domain: cell.domain,
                upper,
                edge_index,
            };
            if upper {
                curve
            } else {
                reverse(&curve)
            }
        })
        .collect()
}

/// Extracts all terminal cap patch co-edges at `z`, oriented toward +z.
/// Mixed-side patches are rejected as not a horizontal terminal section.
pub(super) fn boundary(body: &NurbsBody, z: &Q) -> Result<Vec<OrientedCurve>, String> {
    let mut edges = Vec::new();
    for parent in &body.parents {
        if parent.degrees[2] == 0 {
            continue;
        }
        let lower = parent.knots[2][parent.degrees[2]];
        let upper = parent.knots[2][parent.shape[2]];
        for at_upper in [false, true] {
            let endpoint = if at_upper { upper } else { lower };
            let cells = parent
                .extract_bezier()
                .map_err(|error| format!("{} extraction: {error:?}", parent.id))?;
            for cell in cells
                .iter()
                .filter(|cell| cell.domain[2][usize::from(at_upper)] == endpoint)
            {
                let degrees = cell.block.degrees;
                let cap_k = if at_upper { degrees[2] } else { 0 };
                let adjacent_k = if at_upper { degrees[2] - 1 } else { 1 };
                let mut is_cap = true;
                let mut has_interior_below = false;
                let mut has_interior_above = false;
                let mut adjacent_below = false;
                for u in 0..=degrees[0] {
                    for v in 0..=degrees[1] {
                        let cap = cell.block.controls
                            [(u * (degrees[1] + 1) + v) * (degrees[2] + 1) + cap_k];
                        let z_cap = Q::new(cap[2].into(), cap[3].into());
                        if z_cap != *z {
                            is_cap = false;
                        }
                        for k in 0..=degrees[2] {
                            if k == cap_k {
                                continue;
                            }
                            let inner = cell.block.controls
                                [(u * (degrees[1] + 1) + v) * (degrees[2] + 1) + k];
                            let z_inner = Q::new(inner[2].into(), inner[3].into());
                            if z_inner < *z {
                                has_interior_below = true;
                                if k == adjacent_k {
                                    adjacent_below = true;
                                }
                            } else if z_inner > *z {
                                has_interior_above = true;
                            }
                        }
                    }
                }
                if is_cap {
                    if has_interior_below && has_interior_above {
                        return Err(format!(
                            "cap span crosses zf away from its terminal face: {} cell {:?}",
                            parent.id, cell.domain
                        ));
                    }
                    if !has_interior_below {
                        if !has_interior_above {
                            return Err(format!(
                                "cap span is collapsed in z away from zf: {} cell {:?}",
                                parent.id, cell.domain
                            ));
                        }
                        // This terminal face belongs to material on or above
                        // the floor, not the lower subcomplex being audited.
                        continue;
                    }
                    if !adjacent_below {
                        return Err(format!(
                            "lower cap has no first-order interior thickness: {} cell {:?}",
                            parent.id, cell.domain
                        ));
                    }
                    edges.extend(face_edges(cell, 2, at_upper));
                }
            }
        }
    }
    Ok(edges)
}

pub(super) fn same_boundary(
    source: &[OrientedCurve],
    target: &[OrientedCurve],
) -> Result<(), String> {
    let mut source_boundary = cancel_internal_edges(source.to_vec())?;
    let mut target_boundary = cancel_internal_edges(target.to_vec())?;
    let source_all_lines = line_chain(&source_boundary)?;
    let target_all_lines = line_chain(&target_boundary)?;
    assert_simple_positive_cycle(&source_all_lines)?;
    assert_simple_positive_cycle(&target_all_lines)?;
    let mut source_linear = Vec::new();
    let mut target_linear = Vec::new();
    while let Some(edge) = source_boundary.pop() {
        if let Some(index) = target_boundary
            .iter()
            .position(|candidate| same_curve(&edge, candidate))
        {
            target_boundary.swap_remove(index);
        } else {
            source_linear.push(edge);
        }
    }
    target_linear.extend(target_boundary);
    let source_lines = line_chain(&source_linear)?;
    let target_lines = line_chain(&target_linear)?;
    let mut lines = source_lines.keys().cloned().collect::<Vec<_>>();
    lines.extend(target_lines.keys().cloned());
    lines.sort();
    lines.dedup();
    for line in lines {
        let source_segments = source_lines.get(&line).cloned().unwrap_or_default();
        let target_segments = target_lines.get(&line).cloned().unwrap_or_default();
        let mut cuts = source_segments
            .iter()
            .chain(&target_segments)
            .flat_map(|segment| [segment.lo.clone(), segment.hi.clone()])
            .collect::<Vec<_>>();
        cuts.sort();
        cuts.dedup();
        for pair in cuts.windows(2) {
            let signed_count = |segments: &[LineSegment]| {
                segments
                    .iter()
                    .filter(|segment| segment.lo <= pair[0] && segment.hi >= pair[1])
                    .map(|segment| segment.sign)
                    .sum::<i32>()
            };
            let a = signed_count(&source_segments);
            let b = signed_count(&target_segments);
            if a != b {
                return Err(format!(
                    "cap contour differs on line {line:?}, interval {:?}..{:?}: source {a}, target {b}",
                    pair[0], pair[1]
                ));
            }
            if a.abs() > 1 {
                return Err(format!(
                    "cap contour has overlapping oriented multiplicity {a}"
                ));
            }
        }
    }
    Ok(())
}

fn endpoint(pole: &HomogeneousPoint) -> [Q; 2] {
    [
        &pole.numerator[0] / &pole.weight,
        &pole.numerator[1] / &pole.weight,
    ]
}

#[derive(Clone)]
struct LineSegment {
    lo: Q,
    hi: Q,
    sign: i32,
    axis: usize,
}

fn line_chain(
    curves: &[OrientedCurve],
) -> Result<std::collections::BTreeMap<[Q; 3], Vec<LineSegment>>, String> {
    let mut result = std::collections::BTreeMap::new();
    for edge in curves {
        if edge.poles.len() < 2 {
            continue;
        }
        let start = endpoint(&edge.poles[0]);
        let end = endpoint(edge.poles.last().unwrap());
        let dx = &end[0] - &start[0];
        let dy = &end[1] - &start[1];
        if dx.is_zero() && dy.is_zero() {
            continue;
        }
        let axis = usize::from(dx.is_zero());
        let coordinates = edge
            .poles
            .iter()
            .map(|pole| endpoint(pole)[axis].clone())
            .collect::<Vec<_>>();
        let increasing = coordinates.last().unwrap() > &coordinates[0];
        if coordinates.windows(2).any(|pair| {
            if increasing {
                pair[0] > pair[1]
            } else {
                pair[0] < pair[1]
            }
        }) {
            return Err(format!(
                "cap edge is not monotone: {} axis2-upper={} cell={:?} edge={}",
                edge.parent_id, edge.upper, edge.domain, edge.edge_index
            ));
        }
        for pole in &edge.poles {
            let point = endpoint(pole);
            let cross = &dx * (&point[1] - &start[1]) - &dy * (&point[0] - &start[0]);
            if !cross.is_zero() {
                return Err(format!(
                    "cap edge is curved; needs rational common refinement: {} axis2-upper={} cell={:?} edge={}",
                    edge.parent_id, edge.upper, edge.domain, edge.edge_index
                ));
            }
        }
        let raw_a = dy.clone();
        let raw_b = -dx.clone();
        let (a, b, c) = if !raw_a.is_zero() {
            let c = -(&raw_a * &start[0] + &raw_b * &start[1]);
            (Q::from_integer(1.into()), raw_b / &raw_a, c / raw_a)
        } else {
            let c = -(&raw_b * &start[1]);
            (Q::zero(), Q::from_integer(1.into()), c / raw_b)
        };
        let line = [a, b, c];
        let lo = coordinates.iter().min().unwrap().clone();
        let hi = coordinates.iter().max().unwrap().clone();
        if lo != hi {
            result
                .entry(line)
                .or_insert_with(Vec::new)
                .push(LineSegment {
                    lo,
                    hi,
                    sign: if increasing { 1 } else { -1 },
                    axis,
                });
        }
    }
    Ok(result)
}

fn oriented_segments(
    lines: &std::collections::BTreeMap<[Q; 3], Vec<LineSegment>>,
) -> Result<Vec<([Q; 2], [Q; 2])>, String> {
    let mut result = Vec::new();
    for (line, segments) in lines {
        let axis = segments.first().unwrap().axis;
        if segments.iter().any(|segment| segment.axis != axis) {
            return Err("cap line has inconsistent scalar axes".into());
        }
        let mut cuts = segments
            .iter()
            .flat_map(|segment| [segment.lo.clone(), segment.hi.clone()])
            .collect::<Vec<_>>();
        cuts.sort();
        cuts.dedup();
        for pair in cuts.windows(2) {
            let count = segments
                .iter()
                .filter(|segment| segment.lo <= pair[0] && segment.hi >= pair[1])
                .map(|segment| segment.sign)
                .sum::<i32>();
            if count == 0 {
                continue;
            }
            if count.abs() != 1 {
                return Err(format!("cap contour multiplicity {count} on line {line:?}"));
            }
            let point = |parameter: &Q| {
                if axis == 1 {
                    [-line[2].clone(), parameter.clone()]
                } else {
                    [
                        parameter.clone(),
                        -(&line[0] * parameter + &line[2]) / &line[1],
                    ]
                }
            };
            let a = point(&pair[0]);
            let b = point(&pair[1]);
            result.push(if count > 0 { (a, b) } else { (b, a) });
        }
    }
    Ok(result)
}

fn orient(a: &[Q; 2], b: &[Q; 2], c: &[Q; 2]) -> Q {
    (&b[0] - &a[0]) * (&c[1] - &a[1]) - (&b[1] - &a[1]) * (&c[0] - &a[0])
}

fn on_segment(a: &[Q; 2], b: &[Q; 2], p: &[Q; 2]) -> bool {
    orient(a, b, p).is_zero()
        && p[0] >= a[0].clone().min(b[0].clone())
        && p[0] <= a[0].clone().max(b[0].clone())
        && p[1] >= a[1].clone().min(b[1].clone())
        && p[1] <= a[1].clone().max(b[1].clone())
}

fn segments_intersect(a: &([Q; 2], [Q; 2]), b: &([Q; 2], [Q; 2])) -> bool {
    let (a0, a1) = a;
    let (b0, b1) = b;
    let o1 = orient(a0, a1, b0);
    let o2 = orient(a0, a1, b1);
    let o3 = orient(b0, b1, a0);
    let o4 = orient(b0, b1, a1);
    (o1.is_zero() && on_segment(a0, a1, b0))
        || (o2.is_zero() && on_segment(a0, a1, b1))
        || (o3.is_zero() && on_segment(b0, b1, a0))
        || (o4.is_zero() && on_segment(b0, b1, a1))
        || (o1.is_positive() != o2.is_positive() && o3.is_positive() != o4.is_positive())
}

fn assert_simple_positive_cycle(
    lines: &std::collections::BTreeMap<[Q; 3], Vec<LineSegment>>,
) -> Result<(), String> {
    let edges = oriented_segments(lines)?;
    if edges.len() < 3 {
        return Err(format!("cap contour has {} edges", edges.len()));
    }
    let mut incidence = std::collections::BTreeMap::<[Q; 2], (usize, usize)>::new();
    for (a, b) in &edges {
        incidence.entry(a.clone()).or_default().1 += 1;
        incidence.entry(b.clone()).or_default().0 += 1;
    }
    if incidence
        .values()
        .any(|(incoming, outgoing)| *incoming != 1 || *outgoing != 1)
    {
        return Err(format!(
            "cap contour is not one-in/one-out: {:?}",
            incidence
                .iter()
                .filter(|(_, (incoming, outgoing))| *incoming != 1 || *outgoing != 1)
                .collect::<Vec<_>>()
        ));
    }
    let start = edges[0].0.clone();
    let mut current = start.clone();
    let mut visited = std::collections::BTreeSet::new();
    for _ in 0..edges.len() {
        let Some((index, (_, next))) = edges.iter().enumerate().find(|(_, (a, _))| *a == current)
        else {
            return Err("cap contour has an open chain".into());
        };
        if !visited.insert(index) {
            return Err("cap contour closes before consuming every edge".into());
        }
        current = next.clone();
    }
    if current != start || visited.len() != edges.len() {
        return Err("cap contour is disconnected".into());
    }
    for i in 0..edges.len() {
        for j in i + 1..edges.len() {
            let adjacent = edges[i].0 == edges[j].0
                || edges[i].0 == edges[j].1
                || edges[i].1 == edges[j].0
                || edges[i].1 == edges[j].1;
            if !adjacent && segments_intersect(&edges[i], &edges[j]) {
                return Err(format!("nonadjacent cap edges {i} and {j} intersect"));
            }
        }
    }
    let twice_area = edges
        .iter()
        .map(|(a, b)| &a[0] * &b[1] - &b[0] * &a[1])
        .fold(Q::zero(), |sum, term| sum + term);
    if !twice_area.is_positive() {
        return Err("cap contour has nonpositive orientation".into());
    }
    Ok(())
}
