//! Exact and floating helpers on homogeneous planar Bézier pieces.

use crate::exact::bezier::{split, Q};
use num_traits::{One, ToPrimitive, Zero};

/// Homogeneous planar control `(X, Y, W)`, `W > 0`.
pub(crate) type H = [Q; 3];
/// Affine planar point.
pub(crate) type P = [Q; 2];

pub(crate) fn affine(h: &H) -> P {
    [&h[0] / &h[2], &h[1] / &h[2]]
}

pub(crate) fn float(q: &Q) -> f64 {
    q.to_f64().unwrap_or(f64::NAN)
}

pub(crate) fn float_point(p: &P) -> [f64; 2] {
    [float(&p[0]), float(&p[1])]
}

pub(crate) fn homogeneous(p: &P) -> H {
    [p[0].clone(), p[1].clone(), Q::one()]
}

pub(crate) fn segment(a: &P, b: &P) -> Vec<H> {
    vec![homogeneous(a), homogeneous(b)]
}

fn floating(controls: &[H]) -> Vec<[f64; 3]> {
    controls.iter().map(|h| h.each_ref().map(float)).collect()
}

// Advance one row in the same arithmetic order as the scalar evaluation.
// The caller owns the scratch space, so samples need no per-station allocation.
fn project(row: &mut [[f64; 3]], t: f64) -> [f64; 2] {
    for n in (1..row.len()).rev() {
        for j in 0..n {
            row[j] = std::array::from_fn(|k| (1.0 - t) * row[j][k] + t * row[j + 1][k]);
        }
    }
    [row[0][0] / row[0][2], row[0][1] / row[0][2]]
}

/// Floating evaluation of a homogeneous Bézier piece (selection only).
pub(crate) fn evaluate(controls: &[H], t: f64) -> [f64; 2] {
    project(&mut floating(controls), t)
}

/// Dense floating polyline of a piece (selection only). Convert each
/// rational control once, even when searching many alternative cuts.
pub(crate) fn samples(controls: &[H], count: usize) -> Vec<[f64; 2]> {
    let count = if controls.len() == 2 { 1 } else { count };
    let net = floating(controls);
    let mut row = net.clone();
    (0..=count)
        .map(|i| {
            row.copy_from_slice(&net);
            project(&mut row, i as f64 / count as f64)
        })
        .collect()
}

/// Exact split of a piece at a rational parameter.
pub(crate) fn split_at(controls: &[H], t: &Q) -> (Vec<H>, Vec<H>) {
    split(controls, t)
}

/// The simplest rational within `tolerance` of a floating parameter, kept in
/// the open interval (0, 1).
pub(crate) fn rational_parameter(t: f64, tolerance: f64) -> Option<Q> {
    let lo = Q::from_float((t - tolerance).max(tolerance))?;
    let hi = Q::from_float((t + tolerance).min(1.0 - tolerance))?;
    let q = crate::exact::simplest_rational_between(&lo, &hi)?;
    (q > Q::zero() && q < Q::one()).then_some(q)
}

/// Exact intersection of the line `a + s d` with the segment `c-e`, as the
/// parameter on `c-e`, when the lines are not parallel.
pub(crate) fn line_segment_parameter(a: &P, d: &P, c: &P, e: &P) -> Option<Q> {
    let ce = [&e[0] - &c[0], &e[1] - &c[1]];
    let denominator = &d[0] * &ce[1] - &d[1] * &ce[0];
    if denominator.is_zero() {
        return None;
    }
    let ac = [&c[0] - &a[0], &c[1] - &a[1]];
    Some((&d[1] * &ac[0] - &d[0] * &ac[1]) / denominator)
}

/// Turning angle at `b` of the polyline `a, b, c` (left positive).
pub(crate) fn turning(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    let u = [b[0] - a[0], b[1] - a[1]];
    let v = [c[0] - b[0], c[1] - b[1]];
    (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1])
}

/// Even-odd test of a point against a closed polyline (selection only).
pub(crate) fn inside(polyline: &[[f64; 2]], p: [f64; 2]) -> bool {
    let n = polyline.len();
    let mut result = false;
    for i in 0..n {
        let (a, b) = (polyline[i], polyline[(i + 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if p[0] < x {
                result = !result;
            }
        }
    }
    result
}

/// The circle carrying a rational Bézier piece, as `(centre, radius)`, when
/// the piece lies exactly on a circle with a rational radius. The centre is
/// the intersection of the end normals; the identity
/// `(X - cx W)^2 + (Y - cy W)^2 - rho^2 W^2 = 0` is checked exactly on the
/// power-basis polynomials of the homogeneous controls (any degree).
pub(crate) fn exact_circle(controls: &[H]) -> Option<(P, Q)> {
    use crate::exact::polynomial as poly;
    let n = controls.len().checked_sub(1).filter(|n| *n >= 2)?;
    let points: Vec<P> = controls.iter().map(affine).collect();
    let cross = |a: &P, b: &P| &a[0] * &b[1] - &a[1] * &b[0];
    let dot = |a: &P, b: &P| &a[0] * &b[0] + &a[1] * &b[1];
    let sub = |a: &P, b: &P| -> P { [&a[0] - &b[0], &a[1] - &b[1]] };
    let (p0, pn) = (&points[0], &points[n]);
    let t0 = sub(&points[1], p0);
    let tn = sub(pn, &points[n - 1]);
    if cross(&t0, &tn).is_zero() {
        return None;
    }
    // c = p0 + alpha rot(t0) with (c - pn) . tn = 0.
    let rot0: P = [-t0[1].clone(), t0[0].clone()];
    let alpha = dot(&sub(pn, p0), &tn) / dot(&rot0, &tn);
    let c: P = [&p0[0] + &alpha * &rot0[0], &p0[1] + &alpha * &rot0[1]];
    let r2 = dot(&sub(p0, &c), &sub(p0, &c));
    let rho = poly::rational_sqrt(&r2)?;
    let row = |k: usize| -> poly::Polynomial {
        poly::bernstein_to_power(&controls.iter().map(|h| h[k].clone()).collect::<Vec<_>>())
    };
    let (x, y, w) = (row(0), row(1), row(2));
    let dx = poly::sub(&x, &poly::scale(&w, &c[0]));
    let dy = poly::sub(&y, &poly::scale(&w, &c[1]));
    let identity = poly::sub(
        &poly::add(&poly::mul(&dx, &dx), &poly::mul(&dy, &dy)),
        &poly::scale(&poly::mul(&w, &w), &r2),
    );
    (poly::is_zero(&identity) && !rho.is_zero()).then_some((c, rho))
}
