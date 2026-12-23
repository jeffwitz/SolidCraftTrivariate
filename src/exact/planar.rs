//! Rational planar predicates shared by construction, clipping and provenance.

use super::bezier::Q;
use num_traits::Zero;

pub type Point = [Q; 2];

pub fn sub(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|i| &a[i] - &b[i])
}

pub(crate) fn dot(a: &Point, b: &Point) -> Q {
    &a[0] * &b[0] + &a[1] * &b[1]
}

pub fn cross2(a: &Point, b: &Point) -> Q {
    &a[0] * &b[1] - &a[1] * &b[0]
}

pub fn orient(a: &Point, b: &Point, c: &Point) -> Q {
    cross2(&sub(b, a), &sub(c, a))
}

pub fn signed_area(polygon: &[Point]) -> Q {
    if polygon.is_empty() {
        return Q::zero();
    }
    (0..polygon.len())
        .map(|i| cross2(&polygon[i], &polygon[(i + 1) % polygon.len()]))
        .sum::<Q>()
        / Q::from_integer(2.into())
}

pub fn on_segment(a: &Point, b: &Point, p: &Point) -> bool {
    orient(a, b, p).is_zero()
        && (0..2).all(|i| {
            a[i].clone().min(b[i].clone()) <= p[i] && p[i] <= a[i].clone().max(b[i].clone())
        })
}

/// Closed segments intersect, including endpoint contact and collinear overlap.
pub fn segments_intersect(a: &Point, b: &Point, c: &Point, d: &Point) -> bool {
    let ac = orient(a, b, c);
    let ad = orient(a, b, d);
    let ca = orient(c, d, a);
    let cb = orient(c, d, b);
    (ac.is_zero() && on_segment(a, b, c))
        || (ad.is_zero() && on_segment(a, b, d))
        || (ca.is_zero() && on_segment(c, d, a))
        || (cb.is_zero() && on_segment(c, d, b))
        || (ac * ad < Q::zero() && ca * cb < Q::zero())
}

pub fn lerp(a: &Point, b: &Point, t: &Q) -> Point {
    std::array::from_fn(|i| &a[i] + t * (&b[i] - &a[i]))
}

/// Corner Jacobians of the counter-clockwise bilinear quadrilateral map.
pub fn quad_determinants(quad: &[Point; 4]) -> [Q; 4] {
    std::array::from_fn(|i| orient(&quad[i], &quad[(i + 1) % 4], &quad[(i + 3) % 4]))
}

/// Intersect a convex subject with every closed left half-plane of the
/// directed clipper. For a simple CCW clipper this computes its visibility
/// kernel within the subject, not a general nonconvex polygon Boolean.
pub(crate) fn clip(subject: &[Point], clipper: &[Point]) -> Vec<Point> {
    let mut polygon = subject.to_vec();
    for i in 0..clipper.len() {
        let (a, b) = (&clipper[i], &clipper[(i + 1) % clipper.len()]);
        let input = std::mem::take(&mut polygon);
        if input.is_empty() {
            break;
        }
        for j in 0..input.len() {
            let (p, r) = (&input[j], &input[(j + 1) % input.len()]);
            let dp = orient(a, b, p);
            let dr = orient(a, b, r);
            if dp >= Q::zero() {
                polygon.push(p.clone());
            }
            if (dp < Q::zero() && dr > Q::zero()) || (dp > Q::zero() && dr < Q::zero()) {
                let t = &dp / (&dp - &dr);
                polygon.push(lerp(p, r, &t));
            }
        }
        polygon.dedup();
    }
    polygon
}

/// Exact parity in a simple loop, for a point known not to be on the boundary.
pub(crate) fn inside(polygon: &[Point], p: &Point) -> bool {
    let mut crossings = false;
    for i in 0..polygon.len() {
        let (a, b) = (&polygon[i], &polygon[(i + 1) % polygon.len()]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let t = (&p[1] - &a[1]) / (&b[1] - &a[1]);
            let x = &a[0] + t * (&b[0] - &a[0]);
            if x > p[0] {
                crossings = !crossings;
            }
        }
    }
    crossings
}

/// Minimum squared distance between two closed segments, including ties at
/// a shared endpoint. For disjoint segments at least one foot is an endpoint.
pub(crate) fn gap_squared(a: &Point, b: &Point, c: &Point, d: &Point) -> Q {
    if segments_intersect(a, b, c, d) {
        return Q::zero();
    }
    let distance = |x: &Point, y: &Point, p: &Point| {
        let e = sub(y, x);
        let n = dot(&e, &e);
        let delta = if n.is_zero() {
            sub(p, x)
        } else {
            let t = dot(&sub(p, x), &e).max(Q::zero()).min(n.clone()) / n;
            sub(p, &lerp(x, y, &t))
        };
        dot(&delta, &delta)
    };
    distance(a, b, c)
        .min(distance(a, b, d))
        .min(distance(c, d, a))
        .min(distance(c, d, b))
}
