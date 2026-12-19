//! Build one shared polygon for all radii. Its edges have rational unit
//! normals. Reject unless a whole-loop homotopy moves at most APPROX.
use super::*;
use crate::exact::{bezier::split, planar::orient, polynomial::sqrt_enclosure};

const MAX_LEAVES: usize = 16384;
const MAX_DEPTH: usize = 24;
const HALF_ANGLE_BITS: usize = 48;

fn capsule(p: &Point, a: &Point, b: &Point, eps2: &Q) -> bool {
    let v = sub(b, a);
    let r = sub(p, a);
    let t = dot(&r, &v);
    let len = dot(&v, &v);
    if !t.is_positive() {
        return dot(&r, &r) <= *eps2;
    }
    if t >= len {
        let s = sub(p, b);
        return dot(&s, &s) <= *eps2;
    }
    let det = cross2(&r, &v);
    &det * &det <= eps2 * len
}

fn flatten(a: &Arc, eps2: &Q, depth: usize, out: &mut Vec<Vec<Point>>) -> Result<()> {
    if out.len() >= MAX_LEAVES {
        return Err(Refusal::SubdivisionLimit);
    }
    let p: Vec<_> = a.iter().map(point).collect();
    if p.iter().all(|q| capsule(q, &p[0], p.last().unwrap(), eps2)) {
        out.push(p);
        return Ok(());
    }
    if depth == MAX_DEPTH {
        return Err(Refusal::SubdivisionLimit);
    }
    let (left, right) = split(a, &Q::new(1.into(), 2.into()));
    flatten(&left, eps2, depth + 1, out)?;
    flatten(&right, eps2, depth + 1, out)
}

// Keep source indices, not just vertices: a hull edge may cross many
// source spans. The final capsule proof checks every skipped control.
fn hull(points: &[Vec<Point>]) -> Result<Vec<usize>> {
    let p = |i: usize| &points[i][0];
    let mut ids: Vec<usize> = (0..points.len()).collect();
    ids.sort_by(|&i, &j| p(i).cmp(p(j)));
    let mut ring = Vec::new();
    for _ in 0..2 {
        let mut half = Vec::new();
        for &i in &ids {
            while let [.., j, k] = half.as_slice() {
                if orient(p(*j), p(*k), p(i)).is_positive() {
                    break;
                }
                half.pop();
            }
            half.push(i);
        }
        half.pop();
        ring.extend(half);
        ids.reverse();
    }
    if ring.len() < 3 || pairs(&ring).filter(|(i, j)| i >= j).count() != 1 {
        return Err(Refusal::IndeterminatePolygon);
    }
    Ok(ring)
}

// Rational stereographic coordinates: the square-root enclosure only
// proposes a slope. Vertex displacement and orientation are checked exactly.
fn normal(v: &Point) -> Result<Point> {
    let v = right(v);
    if let Some(q) = unit(&v) {
        return Ok(q);
    }
    let i = usize::from(v[1].abs() > v[0].abs());
    let x = &v[1 - i] / v[i].abs();
    let (_, h) = sqrt_enclosure(&(Q::one() + &x * &x), HALF_ANGLE_BITS)
        .map_err(|_| Refusal::IndeterminatePolygon)?;
    let grid = Q::from_integer(num_bigint::BigInt::one() << HALF_ANGLE_BITS);
    let t = (&grid * x / (h + Q::one())).round() / grid;
    let w = Q::one() + &t * &t;
    let mut p = [v[i].signum() * (Q::one() - &t * &t) / &w, (&t + &t) / w];
    p.swap(0, i);
    Ok(p)
}

pub(super) struct Edge {
    start: Point,
    normal: Point,
}

pub(super) fn polygon(arcs: &[Arc], eps: &Q) -> Result<Vec<Edge>> {
    let half = eps / Q::from_integer(2.into());
    let eps2 = &half * &half;
    let mut leaves = Vec::new();
    for a in arcs {
        flatten(a, &eps2, 0, &mut leaves)?;
    }
    let ids = hull(&leaves)?;
    let p = |i: usize| &leaves[i][0];
    let mut normals = Vec::new();
    for (&a, &b) in pairs(&ids) {
        let mut j = a;
        while j != b {
            if !leaves[j].iter().all(|c| capsule(c, p(a), p(b), &eps2)) {
                return Err(Refusal::UnboundedDeviation);
            }
            j = (j + 1) % leaves.len();
        }
        normals.push(normal(&sub(p(b), p(a)))?);
    }
    if !ordered(&normals, true) {
        return Err(Refusal::IndeterminatePolygon);
    }
    let mut edges = Vec::new();
    for (i, &j) in ids.iter().enumerate() {
        let prev = (i + ids.len() - 1) % ids.len();
        let (a, b) = (&normals[prev], &normals[i]);
        // Intersect consecutive support lines through their old starts.
        let v = right(b);
        let t = dot(a, &sub(p(ids[prev]), p(j))) / cross2(a, b);
        let delta = [&t * &v[0], &t * &v[1]];
        if dot(&delta, &delta) > eps2 {
            return Err(Refusal::UnboundedDeviation);
        }
        edges.push(Edge {
            start: shift(p(j), &v, &t),
            normal: b.clone(),
        });
    }
    for (a, b) in pairs(&edges) {
        let v = sub(&b.start, &a.start);
        if !dot(&a.normal, &v).is_zero()
            || !cross2(&a.normal, &v).is_positive()
            || !dot(&a.normal, &a.normal).is_one()
        {
            return Err(Refusal::IndeterminatePolygon);
        }
    }
    Ok(edges)
}

pub(super) fn front(base: &[Edge], distance_mm: RationalMeasure) -> Result<Front> {
    let d = measure(distance_mm);
    let mut arcs = Vec::new();
    for (a, b) in pairs(base) {
        arcs.push(
            [&a.start, &b.start]
                .map(|p| weighted(&shift(p, &a.normal, &d), &Q::one()))
                .to_vec(),
        );
        arcs.extend(corner(&b.start, &a.normal, &b.normal, &d)?);
    }
    Ok(Front { distance_mm, arcs })
}
