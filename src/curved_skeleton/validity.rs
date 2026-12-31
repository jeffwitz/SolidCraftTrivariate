//! Exact boundary certificates for curved sketch loops.
//!
//! Positive-weight rational spans lie in the convex hull of their Euclidean
//! controls. If the hulls of non-adjacent spans are strictly separated and
//! adjacent spans meet only at their shared endpoint (open half-plane cone
//! test), every loop is simple, the loops are pairwise disjoint and each is
//! isotopic to its exact endpoint polygon through the chord-to-curve homotopy
//! inside those hulls. Nesting of the exact endpoint polygons is then compared
//! with the rounded skeleton handed to the polygon planner.

use super::cells::{euclid, loops, SpanKey};
use super::input::Sketch;
use crate::exact::bezier::Q;
use num_bigint::BigInt;
use num_traits::{Signed, Zero};
use std::cmp::Ordering;
use std::collections::BTreeSet;

use crate::exact::planar::{cross2 as turn, dot, inside, sub, Point as P};

fn upper_half(v: &P) -> bool {
    v[1].is_positive() || (v[1].is_zero() && v[0].is_positive())
}

fn angular(a: &P, b: &P) -> Ordering {
    match (upper_half(a), upper_half(b)) {
        (true, false) => Ordering::Less,
        (false, true) => Ordering::Greater,
        _ => Q::zero().cmp(&turn(a, b)),
    }
}

/// Whether all nonzero vectors lie in one open half-plane.
fn open_half_plane(vectors: Vec<P>) -> bool {
    let mut v: Vec<P> = vectors
        .into_iter()
        .filter(|x| !(x[0].is_zero() && x[1].is_zero()))
        .collect();
    if v.len() <= 1 {
        return true;
    }
    v.sort_by(angular);
    v.dedup_by(|b, a| turn(a, b).is_zero() && dot(a, b).is_positive());
    if v.len() == 1 {
        return true;
    }
    (0..v.len()).any(|i| turn(&v[i], &v[(i + 1) % v.len()]).is_negative())
}

/// Convex hull in counterclockwise order (collinear points removed).
pub(crate) fn hull(mut points: Vec<P>) -> Vec<P> {
    points.sort();
    points.dedup();
    if points.len() <= 2 {
        return points;
    }
    let mut lower: Vec<P> = Vec::new();
    for p in &points {
        while lower.len() >= 2
            && !turn(
                &sub(&lower[lower.len() - 1], &lower[lower.len() - 2]),
                &sub(p, &lower[lower.len() - 1]),
            )
            .is_positive()
        {
            lower.pop();
        }
        lower.push(p.clone());
    }
    let mut upper: Vec<P> = Vec::new();
    for p in points.iter().rev() {
        while upper.len() >= 2
            && !turn(
                &sub(&upper[upper.len() - 1], &upper[upper.len() - 2]),
                &sub(p, &upper[upper.len() - 1]),
            )
            .is_positive()
        {
            upper.pop();
        }
        upper.push(p.clone());
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    lower
}

fn axes(h: &[P]) -> Vec<P> {
    let mut out = Vec::new();
    if h.len() == 2 {
        let d = sub(&h[1], &h[0]);
        out.push([-&d[1], d[0].clone()]);
        out.push(d);
    } else if h.len() > 2 {
        for i in 0..h.len() {
            let d = sub(&h[(i + 1) % h.len()], &h[i]);
            out.push([-&d[1], d[0].clone()]);
        }
    }
    out
}

fn range(h: &[P], axis: &P) -> (Q, Q) {
    let values: Vec<Q> = h.iter().map(|p| dot(p, axis)).collect();
    (
        values.iter().min().cloned().unwrap(),
        values.iter().max().cloned().unwrap(),
    )
}

/// Strict separation of two convex hulls by the separating-axis theorem.
pub(crate) fn separated(a: &[P], b: &[P]) -> bool {
    axes(a).iter().chain(axes(b).iter()).any(|axis| {
        let (a0, a1) = range(a, axis);
        let (b0, b1) = range(b, axis);
        a1 < b0 || b1 < a0
    })
}

struct Hull {
    key: SpanKey,
    points: Vec<P>,
    lo: P,
    hi: P,
    hull: Vec<P>,
}

/// Spans whose hull certificate fails; empty when the boundary is certified.
pub(crate) fn conflicts(sketch: &Sketch) -> BTreeSet<SpanKey> {
    conflicts_with(sketch, joint)
}

/// This certificate concerns the spans and their chord homotopies only.
/// It must not be used by planners that require separated control hulls.
pub(super) fn outline_conflicts(sketch: &Sketch) -> BTreeSet<SpanKey> {
    conflicts_with(sketch, |a, b| joint(a, b) || tangent_joint(a, b))
}

/// At the start of a cusp the control rays can coincide. A common supporting
/// line still separates the rational spans all the way to their chords if
/// at least one far endpoint lies strictly on its side. Its Bernstein weight
/// is positive on the whole open interval. Simplicity of each span and its
/// homotopy is checked independently by projection along the chord.
fn tangent_joint(a: &[P], b: &[P]) -> bool {
    let v = &b[0];
    if a.last() != Some(v) || a.len() < 2 || b.len() < 2 {
        return false;
    }
    let da = sub(&a[a.len() - 2], v);
    let db = sub(&b[1], v);
    if !turn(&da, &db).is_zero() || !dot(&da, &db).is_positive() {
        return false;
    }
    let side = |p: &P| turn(&da, &sub(p, v));
    let opposite = |left: &[P], right: &[P]| {
        left.iter().all(|p| !side(p).is_negative()) && right.iter().all(|p| !side(p).is_positive())
    };
    (!side(&a[0]).is_zero() || !side(b.last().unwrap()).is_zero())
        && (opposite(a, b) || opposite(b, a))
}

fn conflicts_with(sketch: &Sketch, connected: fn(&[P], &[P]) -> bool) -> BTreeSet<SpanKey> {
    let loops = loops(sketch);
    let mut hulls = Vec::new();
    for (l, spans) in loops.iter().enumerate() {
        for (s, span) in spans.iter().enumerate() {
            let points: Vec<P> = span.controls.iter().map(euclid).collect();
            let lo = [0, 1].map(|i| points.iter().map(|p| p[i].clone()).min().unwrap());
            let hi = [0, 1].map(|i| points.iter().map(|p| p[i].clone()).max().unwrap());
            hulls.push(Hull {
                key: (l, s),
                hull: hull(points.clone()),
                points,
                lo,
                hi,
            });
        }
    }
    let mut bad = BTreeSet::new();
    for i in 0..hulls.len() {
        for j in i + 1..hulls.len() {
            let (a, b) = (&hulls[i], &hulls[j]);
            let same = a.key.0 == b.key.0;
            let n = loops[a.key.0].len();
            let next = |x: usize| (x + 1) % n;
            let ok = if same && next(a.key.1) == b.key.1 {
                connected(&a.points, &b.points)
            } else if same && next(b.key.1) == a.key.1 {
                connected(&b.points, &a.points)
            } else {
                (0..2).any(|k| a.hi[k] < b.lo[k] || b.hi[k] < a.lo[k])
                    || separated(&a.hull, &b.hull)
            };
            if !ok {
                bad.insert(a.key);
                bad.insert(b.key);
            }
        }
    }
    bad
}

/// Spans that an offset-polygon edge does not clear strictly (the collar of
/// a curved loop must not meet any curve, including its own).
pub(crate) fn clearance(
    sketch: &Sketch,
    polygons: &[Vec<[i32; 2]>],
    k: &BigInt,
) -> BTreeSet<SpanKey> {
    let kq = Q::from_integer(k.clone());
    let loops = loops(sketch);
    let hulls: Vec<(SpanKey, Vec<P>)> = loops
        .iter()
        .enumerate()
        .flat_map(|(l, spans)| {
            spans
                .iter()
                .enumerate()
                .map(move |(s, span)| ((l, s), hull(span.controls.iter().map(euclid).collect())))
        })
        .collect();
    let mut bad = BTreeSet::new();
    for (l, spans) in loops.iter().enumerate() {
        if !super::cells::is_curved(spans) {
            continue;
        }
        let polygon = &polygons[l];
        let n = polygon.len();
        for e in 0..n {
            let point = |v: [i32; 2]| v.map(|c| Q::from_integer(BigInt::from(c)) / &kq);
            let segment = vec![point(polygon[e]), point(polygon[(e + 1) % n])];
            for (key, h) in &hulls {
                if !separated(&segment, h) {
                    bad.insert((l, e));
                    bad.insert(*key);
                }
            }
        }
    }
    bad
}

/// `first` ends where `second` starts: hulls meet only at that point.
pub(crate) fn joint(first: &[P], second: &[P]) -> bool {
    let p = &second[0];
    let mut generators: Vec<P> = first[..first.len() - 1].iter().map(|q| sub(p, q)).collect();
    generators.extend(second[1..].iter().map(|r| sub(r, p)));
    open_half_plane(generators)
}

/// A positive-weight rational span is injective when its control
/// projections along its chord are nondecreasing and its endpoints differ.
/// This supplies the within-span obligation in addition to pair separation.
pub(super) fn uncertified_simple_spans(sketch: &Sketch) -> BTreeSet<SpanKey> {
    let mut result = BTreeSet::new();
    for (l, spans) in loops(sketch).iter().enumerate() {
        for (i, span) in spans.iter().enumerate() {
            let points: Vec<_> = span.controls.iter().map(euclid).collect();
            let d = sub(points.last().expect("span"), &points[0]);
            if dot(&d, &d).is_zero()
                || points
                    .windows(2)
                    .any(|p| dot(&sub(&p[1], &p[0]), &d).is_negative())
            {
                result.insert((l, i));
            }
        }
    }
    result
}

pub(super) fn separate_holes(sketch: &Sketch) -> Result<(), &'static str> {
    let polys: Vec<Vec<P>> = loops(sketch)
        .iter()
        .map(|s| s.iter().map(|p| euclid(&p.controls[0])).collect())
        .collect();
    for (i, p) in polys.iter().enumerate().skip(1) {
        if !inside(&polys[0], &p[0])
            || polys[1..]
                .iter()
                .enumerate()
                .any(|(j, other)| j + 1 != i && inside(other, &p[0]))
        {
            return Err("profile_cut_outside_stock_or_nested");
        }
    }
    Ok(())
}

/// The planner polygons must preserve the exact endpoint-polygon nesting.
pub(crate) fn nesting(
    sketch: &Sketch,
    polygons: &[Vec<[i32; 2]>],
    k: &BigInt,
) -> Result<(), &'static str> {
    let kq = Q::from_integer(k.clone());
    let exact: Vec<Vec<P>> = loops(sketch)
        .iter()
        .map(|spans| spans.iter().map(|s| euclid(&s.controls[0])).collect())
        .collect();
    let planned: Vec<Vec<P>> = polygons
        .iter()
        .map(|l| {
            l.iter()
                .map(|v| v.map(|c| Q::from_integer(BigInt::from(c)) / &kq))
                .collect()
        })
        .collect();
    for i in 0..exact.len() {
        for j in 0..exact.len() {
            if i != j && inside(&exact[i], &exact[j][0]) != inside(&planned[i], &exact[j][0]) {
                return Err("curved_skeleton_planner_polygon_changed_loop_nesting");
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: i64, y: i64) -> P {
        [Q::from_integer(x.into()), Q::from_integer(y.into())]
    }

    #[test]
    fn cone_test_accepts_corners_and_tangent_joints_and_rejects_backtracking() {
        // Corner at the origin: incoming from +x, outgoing to +y.
        assert!(joint(&[p(4, 0), p(0, 0)], &[p(0, 0), p(0, 4)]));
        // Straight tangent continuation.
        assert!(joint(&[p(-4, 0), p(0, 0)], &[p(0, 0), p(4, 0)]));
        // Outgoing span folds back over the incoming one.
        assert!(!joint(&[p(4, 0), p(0, 0)], &[p(0, 0), p(3, 0)]));
        assert!(!joint(&[p(4, 1), p(0, 0)], &[p(0, 0), p(4, -1), p(4, 1)]));
    }

    #[test]
    fn separating_axes_are_strict() {
        let a = hull(vec![p(0, 0), p(2, 0), p(1, 2)]);
        let b = hull(vec![p(3, 0), p(5, 0), p(4, 2)]);
        let c = hull(vec![p(2, 0), p(4, 0), p(3, 2)]);
        assert!(separated(&a, &b));
        assert!(!separated(&a, &c));
        let s = hull(vec![p(0, 0), p(4, 0)]);
        let t = hull(vec![p(5, 0), p(9, 0)]);
        assert!(separated(&s, &t));
    }
}
