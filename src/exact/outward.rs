//! Small binary64 enclosures. Invalid arithmetic propagates an unbounded
//! result. No rounded predictor, inverse or midpoint is itself a proof.
use super::{bezier::Q, polynomial as poly};
use num_traits::{One, ToPrimitive};
use std::{
    array::from_fn,
    ops::{Add, Mul, Sub},
};

#[derive(Clone, Copy, Debug)]
pub(crate) struct B(pub f64, pub f64);
impl B {
    pub const ALL: Self = Self(f64::NEG_INFINITY, f64::INFINITY);
    pub fn point(x: f64) -> Self {
        if x.is_finite() {
            Self(x, x)
        } else {
            Self::ALL
        }
    }
    pub fn rational(q: &Q) -> Self {
        let Some(v) = q.to_f64() else {
            return Self::ALL;
        };
        if Q::from_float(v).as_ref() == Some(q) {
            return Self::point(v);
        }
        let (a, b) = (v.next_down(), v.next_up());
        if Q::from_float(a).is_some_and(|x| x <= *q) && Q::from_float(b).is_some_and(|x| x >= *q) {
            Self(a, b)
        } else {
            Self::ALL
        }
    }
    pub fn valid(self) -> bool {
        self.0.is_finite() && self.1.is_finite() && self.0 <= self.1
    }
    pub fn mid(self) -> f64 {
        (self.0 + self.1) * 0.5
    }
    pub fn hull(self, b: Self) -> Self {
        Self(self.0.min(b.0), self.1.max(b.1))
    }
    pub fn abs(self) -> f64 {
        self.0.abs().max(self.1.abs())
    }
    pub fn widen(self, d: f64) -> Self {
        self + Self(-d, d)
    }
    fn round(a: f64, b: f64) -> Self {
        if a.is_finite() && b.is_finite() {
            Self(a.next_down(), b.next_up())
        } else {
            Self::ALL
        }
    }
}
impl Add for B {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self::round(self.0 + b.0, self.1 + b.1)
    }
}
impl Sub for B {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self::round(self.0 - b.1, self.1 - b.0)
    }
}
impl Mul for B {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        if !self.valid() || !b.valid() {
            return Self::ALL;
        }
        let [a, c, d, e] = [self.0 * b.0, self.0 * b.1, self.1 * b.0, self.1 * b.1];
        Self::round(a.min(c).min(d.min(e)), a.max(c).max(d.max(e)))
    }
}

/// Map values at distinct rational abscissae to Bernstein coefficients
/// on each half interval. Exact Lagrange polynomials, outward final entries.
pub(crate) fn half_matrices<const N: usize>(nodes: [f64; N]) -> Result<Vec<[B; N]>, &'static str> {
    let xs = nodes
        .map(|x| Q::from_float(x).ok_or("invalid interpolation node"))
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?;
    let mut cols = vec![];
    for (i, x) in xs.iter().enumerate() {
        let mut p = vec![Q::one()];
        for (j, y) in xs.iter().enumerate() {
            if i == j {
                continue;
            }
            if x == y {
                return Err("duplicate interpolation node");
            }
            p = poly::mul(&p, &vec![-y / (x - y), (x - y).recip()]);
        }
        let row = poly::power_to_bernstein(&p, N - 1)?;
        let (mut a, b) = poly::split_bernstein_half(&row)?;
        a.extend(b);
        cols.push(a);
    }
    Ok((0..2 * N)
        .map(|j| from_fn(|i| B::rational(&cols[i][j])))
        .collect())
}

/// Enclose a tensor polynomial of coordinate degrees below N over
/// [0,1]². The caller supplies enclosures of its interpolation values.
pub(crate) fn tensor_hull<const N: usize, const K: usize>(
    matrix: &[[B; N]],
    points: &[[[B; K]; N]; N],
) -> [B; K] {
    let mut bounds = [B(f64::INFINITY, f64::NEG_INFINITY); K];
    for a in matrix {
        let rows: [[B; K]; N] =
            from_fn(|i| from_fn(|k| (0..N).fold(B::point(0.), |s, j| s + a[j] * points[i][j][k])));
        for b in matrix {
            for k in 0..K {
                let c = (0..N).fold(B::point(0.), |s, j| s + b[j] * rows[j][k]);
                bounds[k] = bounds[k].hull(c);
            }
        }
    }
    bounds
}

/// Bicubic interval evaluation and midpoint subdivision, row-major.
pub(crate) fn bicubic<const K: usize>(net: &[[B; K]; 16], u: B, v: B) -> [B; K] {
    let weights = |x: B| {
        let h = B::point(1.) - x;
        [
            h * h * h,
            B::point(3.) * h * h * x,
            B::point(3.) * h * x * x,
            x * x * x,
        ]
    };
    let (a, b) = (weights(u), weights(v));
    let mut p = [B::point(0.); K];
    for i in 0..16 {
        let w = a[i / 4] * b[i % 4];
        for k in 0..K {
            p[k] = p[k] + w * net[i][k]
        }
    }
    p
}

/// Restrict each Bernstein line to its left and right halves.
/// Tensor layouts have the last coordinate varying fastest.
pub(crate) fn half_lines<const K: usize>(
    input: &[[B; K]],
    out: [&mut [[B; K]]; 2],
    n: usize,
    stride: usize,
) {
    let h = B::point(0.5);
    let mut line = Vec::with_capacity(n);
    for base in (0..input.len()).step_by(n * stride) {
        for j in 0..stride {
            let at = |i: usize| base + j + i * stride;
            line.clear();
            line.extend((0..n).map(|i| input[at(i)]));
            for d in 0..n {
                out[0][at(d)] = line[0];
                out[1][at(n - 1 - d)] = line[n - 1 - d];
                for i in 0..n - 1 - d {
                    line[i] = from_fn(|k| (line[i][k] + line[i + 1][k]) * h);
                }
            }
        }
    }
}

pub(crate) fn bisect_cubic<const K: usize>(p: &[[B; K]; 16], axis: usize) -> [[[B; K]; 16]; 2] {
    let mut r = [*p; 2];
    let [a, b] = &mut r;
    half_lines(p, [a, b], 4, if axis == 0 { 4 } else { 1 });
    r
}
