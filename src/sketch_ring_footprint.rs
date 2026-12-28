//! From sketch contours to a conforming rational quadrilateral footprint.
use crate::{
    constraint_system::Ratio,
    sketch_arrangement::{Arrangement, FaceClass},
    sketch_convex_hosts::host_candidates,
    sketch_convex_rings::plan_convex_rings,
    sketch_layers::{orient, ratio, SketchLayers, SketchLoop},
    sketch_quads::{centroid, cross, midpoint},
};
type Point = [Ratio; 2];
type Quad = [Point; 4];
type HostPlan = Vec<Vec<Point>>;
type HostPlanner = fn(&[Point], &[Vec<Point>]) -> Vec<HostPlan>;

fn ccw(contour: &SketchLoop) -> Option<Vec<Point>> {
    let v = &contour.vertices;
    let n = v.len();
    let sign = orient(v[0], v[1], v[2]).signum();
    if sign == 0 || !(0..n).all(|i| orient(v[i], v[(i + 1) % n], v[(i + 2) % n]).signum() == sign) {
        return None;
    }
    let mut points: Vec<_> = v.iter().map(|p| p.map(ratio)).collect();
    if sign < 0 {
        points.reverse()
    }
    let first = points.iter().enumerate().min_by_key(|(_, p)| *p)?.0;
    points.rotate_left(first);
    Some(points)
}

// Choose a strictly convex ladder across the footprint of a blind cut.
// Rank rotations by the largest corner Jacobian distortion.
fn cap(poly: &[Point]) -> Option<Vec<Quad>> {
    let n = poly.len();
    let mut best: Option<(f64, Vec<Quad>)> = None;
    for start in 0..n / 2 {
        let p = |i: usize| poly[(start + i) % n];
        let quads: Vec<Quad> = (0..n / 2 - 1)
            .map(|i| [p(i), p(i + 1), p(n - 2 - i), p(n - 1 - i)])
            .collect();
        let mut worst = 0.0_f64;
        for q in &quads {
            for i in 0..4 {
                let [a, b, d] = [q[i], q[(i + 1) % 4], q[(i + 3) % 4]];
                let det = cross(a, b, d).ok()?;
                if det.numerator() <= 0 {
                    worst = f64::INFINITY;
                    break;
                }
                let [a, b, d] =
                    [a, b, d].map(|p| p.map(|v| v.numerator() as f64 / v.denominator() as f64));
                let norm: f64 = (0..2)
                    .map(|k| (b[k] - a[k]).powi(2) + (d[k] - a[k]).powi(2))
                    .sum();
                worst = worst.max(norm / (det.numerator() as f64 / det.denominator() as f64));
            }
        }
        if worst.is_finite() && best.as_ref().is_none_or(|(score, _)| worst < *score) {
            best = Some((worst, quads))
        }
    }
    best.map(|(_, quads)| quads)
}

pub(super) fn visit(job: &SketchLayers, mut consider: impl FnMut(Arrangement)) {
    visit_with(job, host_candidates, &mut consider)
}

pub(super) fn visit_lookahead(job: &SketchLayers, mut consider: impl FnMut(Arrangement)) {
    visit_with(
        job,
        crate::sketch_convex_hosts::host_candidates_lookahead,
        &mut consider,
    )
}

fn polygons(job: &SketchLayers) -> Option<(Vec<Point>, Vec<Vec<Point>>)> {
    Some((
        ccw(&job.outer)?,
        job.cuts
            .iter()
            .map(|(l, _)| ccw(l))
            .collect::<Option<_>>()?,
    ))
}

/// Geometry proposals only. Do not construct a legacy arrangement, replace
/// operation history or accept a blind footprint as a through section.
pub(crate) fn through_rings(job: &SketchLayers, submit: impl FnMut(Vec<Quad>)) {
    if job.force_triangulation
        || !job.guides.is_empty()
        || job.cuts.is_empty()
        || job
            .operations
            .as_ref()
            .is_some_and(|ops| ops.iter().any(|&add| add))
        || job.cuts.iter().any(|(_, z)| *z != [0, job.height])
    {
        return;
    }
    if let Some((stock, holes)) = polygons(job) {
        visit_rings(&stock, &holes, host_candidates, submit);
    }
}

fn visit_with(
    job: &SketchLayers,
    host_candidates: HostPlanner,
    consider: &mut impl FnMut(Arrangement),
) {
    if job.force_triangulation
        || !job.guides.is_empty()
        || job.operations.is_some()
        || job.cuts.is_empty()
    {
        return;
    }
    let Some((stock, mut holes)) = polygons(job) else {
        return;
    };
    let mut caps = Vec::new();
    for (hole, (_, interval)) in holes.iter_mut().zip(&job.cuts) {
        if *interval == [0, job.height] {
            continue;
        }
        // A triangular floor needs three genuine corners per boundary cycle
        // and cannot be one regular quadrilateral. Use the same edge midpoints
        // for the three floor cells and for the adjacent ring.
        if hole.len() == 3 {
            let [a, b, c] = [hole[0], hole[1], hole[2]];
            let (Ok(ab), Ok(bc), Ok(ca), Ok(g)) = (
                midpoint(a, b),
                midpoint(b, c),
                midpoint(c, a),
                centroid([a, b, c]),
            ) else {
                return;
            };
            caps.extend(
                [[a, ab, g, ca], [b, bc, g, ab], [c, ca, g, bc]].map(|q| (q, FaceClass::Void)),
            );
            *hole = vec![a, ab, b, bc, c, ca];
            continue;
        }
        if hole.len() % 2 == 1 {
            let n = hole.len();
            let edge = (0..n)
                .max_by_key(|&i| {
                    let [a, b] = [hole[i], hole[(i + 1) % n]];
                    (0..2)
                        .map(|j| (a[j].numerator() - b[j].numerator()).pow(2))
                        .sum::<i128>()
                })
                .unwrap();
            let Ok(m) = midpoint(hole[edge], hole[(edge + 1) % n]) else {
                return;
            };
            hole.insert(edge + 1, m);
        }
        let Some(quads) = cap(hole) else { return };
        caps.extend(quads.into_iter().map(|q| (q, FaceClass::Void)));
    }
    visit_rings(&stock, &holes, host_candidates, |rings| {
        let mut cells: Vec<_> = rings
            .into_iter()
            .map(|q| (q, FaceClass::Material))
            .collect();
        cells.extend_from_slice(&caps);
        if let Ok(graph) = crate::sketch_radial::graph(job, cells, "convex_ring") {
            consider(graph)
        }
    });
}

fn visit_rings(
    stock: &[Point],
    holes: &[Vec<Point>],
    candidates: HostPlanner,
    mut submit: impl FnMut(Vec<Quad>),
) {
    for hosts in candidates(stock, holes) {
        if let Some(rings) = plan_convex_rings(&hosts, holes) {
            submit(rings)
        }
        let mut order: Vec<_> = (0..holes.len()).collect();
        if let Some(rings) = crate::sketch_optional_ring::rings(&hosts, holes, &order) {
            submit(rings)
        }
        if order.len() > 1 {
            order.reverse();
            if let Some(rings) = crate::sketch_optional_ring::rings(&hosts, holes, &order) {
                submit(rings)
            }
        }
    }
}

/// No authored guide, floor or additive operation may be lost by a planar
/// through-ring proposal. The input contour checks precede both searches.
fn automatic_through(job: &SketchLayers) -> bool {
    job.strategy == crate::sketch_layers::PlannerStrategy::Compact
        && !job.force_triangulation
        && job.guides.is_empty()
        && job.cuts.iter().all(|(_, z)| *z == [0, job.height])
        && !job
            .operations
            .as_ref()
            .is_some_and(|ops| ops.iter().any(|&add| add))
}

/// Move an automatic outline junction just to the end of the protected
/// interval. Coordinates in the graph and in supports use the doubled grid.
/// Keep every directed side (including its lineage) and all cell incidences.
pub(super) fn retreat(
    job: &SketchLayers,
    plan: &crate::sketch_layers::Partition,
    supports: &[crate::sketch_corner_supports::Support],
) -> Result<Option<Arrangement>, &'static str> {
    use crate::sketch_layers::point_on_segment;
    if !automatic_through(job)
        || !plan.rectangular_grid
        || plan.graph.faces.len() != plan.blocks.len()
    {
        return Ok(None);
    }
    let mut graph = plan.graph.clone();
    let mut changed = false;
    for support in supports {
        let origin = support.o.map(|v| Ratio::new(v.into(), 1).expect("integer"));
        for end in [support.a, support.b] {
            let stop = [0, 1]
                .map(|i| Ratio::new((support.o[i] * 3 + end[i]).into(), 4).expect("quarter grid"));
            // Within this subsegment there are no other authored vertices,
            // by support admissibility. Only slide a single free junction.
            let mut found = None;
            for (id, &p) in graph.vertices.iter().enumerate() {
                if p != origin && point_on_segment(origin, stop, p)? {
                    if found.is_some() {
                        return Ok(None);
                    }
                    found = Some(id);
                }
            }
            if let Some(id) = found {
                changed |= graph.vertices[id] != stop;
                graph.vertices[id] = stop;
            }
        }
    }
    if !changed {
        return Ok(None);
    }
    // Strict turns on all faces retain the oriented tiling: the boundary
    // is unchanged and opposite internal directed sides still cancel.
    for face in &graph.faces {
        let Ok(ids): Result<[usize; 4], _> = face.vertices.as_slice().try_into() else {
            return Ok(None);
        };
        if !crate::sketch_radial::convex(ids.map(|i| graph.vertices[i]))? {
            return Ok(None);
        }
    }
    Ok(Some(graph))
}

/// Join opposite *whole* sides of two disjoint convex through cuts in convex
/// stock. A CCW bridge traverses each selected cut edge backwards: its open
/// interior lies outside both supporting half-planes of the cuts. The other
/// sides close a single (not necessarily convex) inner cycle for the walk.
pub(super) fn visit_facing(job: &SketchLayers, mut consider: impl FnMut(Arrangement)) {
    let [(left, _), (right, _)] = job.cuts.as_slice() else {
        return;
    };
    if !automatic_through(job) {
        return;
    }
    let (Some(stock), Some(a), Some(b)) = (ccw(&job.outer), ccw(left), ccw(right)) else {
        return;
    };
    // One optional junction at each outer midpoint is clear of both end
    // reserves. All actual corners remain mandatory, even on the short sides.
    let mut points = Vec::new();
    let mut required = Vec::new();
    for (i, &p) in stock.iter().enumerate() {
        let Ok(m) = midpoint(p, stock[(i + 1) % stock.len()]) else {
            return;
        };
        points.extend([p, m]);
        required.extend([true, false]);
    }
    if a.len() + b.len() > points.len() {
        return;
    }
    for (i, &u) in a.iter().enumerate() {
        for (j, &w) in b.iter().enumerate() {
            let bridge = [a[(i + 1) % a.len()], u, b[(j + 1) % b.len()], w];
            if !matches!(crate::sketch_radial::convex(bridge), Ok(true)) {
                continue;
            }
            let mut rim = a.clone();
            rim.rotate_left(i + 1);
            let mut other = b.clone();
            other.rotate_left(j + 1);
            rim.extend(other);
            // Every rim side is consumed once. Shared spokes cancel in
            // opposite directions. Positive cell windings then sum to
            // stock minus both cuts, including at the two new joins.
            let Some(mut cells) = crate::sketch_optional_ring::walk(
                &points,
                &required,
                &rim,
                crate::sketch_convex_rings::quality,
            ) else {
                continue;
            };
            cells.push(bridge);
            let faces = cells
                .into_iter()
                .map(|q| (q, FaceClass::Material))
                .collect();
            if let Ok(graph) = crate::sketch_radial::graph(job, faces, "facing_ring") {
                consider(graph);
            }
        }
    }
}
