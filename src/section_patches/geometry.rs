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

/// Floating evaluation of a homogeneous Bézier piece (selection only).
pub(crate) fn evaluate(controls: &[H], t: f64) -> [f64; 2] {
    let mut row: Vec<[f64; 3]> = controls
        .iter()
        .map(|h| [float(&h[0]), float(&h[1]), float(&h[2])])
        .collect();
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| std::array::from_fn(|k| (1.0 - t) * w[0][k] + t * w[1][k]))
            .collect();
    }
    [row[0][0] / row[0][2], row[0][1] / row[0][2]]
}

/// Dense floating polyline of a piece (selection only).
pub(crate) fn samples(controls: &[H], count: usize) -> Vec<[f64; 2]> {
    if controls.len() == 2 {
        return vec![evaluate(controls, 0.0), evaluate(controls, 1.0)];
    }
    (0..=count)
        .map(|i| evaluate(controls, i as f64 / count as f64))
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
