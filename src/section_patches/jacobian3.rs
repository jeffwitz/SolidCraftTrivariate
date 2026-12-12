//! Exact Jacobian certificate of a rational Bézier volume cell, with zeros
//! admitted only on declared boundary rails.
//!
//! For the homogeneous map `H = (X, Y, Z, W)` (`W > 0`) the Jacobian of
//! `(X/W, Y/W, Z/W)` has the sign of `N = det(H_u, H_v, H_w, H)` (equal to
//! `W^4` times it). `N` is computed exactly in the tensor Bernstein basis.
//! The cell is certified when, after at most `MAX_DEPTH` halvings (cycling
//! through the axes), every leaf has all coefficients nonnegative and, for
//! every closed face, edge or vertex of the leaf not contained in a declared
//! rail (and for the open leaf itself), at least one positive coefficient
//! carried by it. The Bernstein functions carried by a face are positive in
//! its relative interior, so `N > 0` everywhere off the rails (and `N >= 0`
//! on them).

use crate::exact::bezier::Q;
use num_bigint::BigInt;
use num_traits::{Signed, Zero};

const MAX_DEPTH: usize = 4;

/// The validation context of a certificate: method, its parameters and
/// the tolerances it relies on. A reused certificate is valid only in the
/// same context (bump `METHOD` whenever the criterion changes).
pub(crate) fn context() -> String {
    const METHOD: &str = "jacobian3/face-support/exact-refutation/1";
    let (a, q) = (crate::tolerance::APPROX, crate::tolerance::QUANTUM);
    format!(
        "solidcraft-trivariate {} {METHOD} depth {MAX_DEPTH} approx {}/{} quantum {}/{}",
        env!("CARGO_PKG_VERSION"),
        a.numerator,
        a.denominator,
        q.numerator,
        q.denominator
    )
}

/// A rail: per axis, `Some(false)` (parameter 0), `Some(true)` (parameter
/// 1) or `None` (free). An edge rail fixes two axes.
pub(crate) type Rail = [Option<bool>; 3];

/// `N` in the tensor Bernstein basis, up to a positive constant factor
/// (integer coefficients: every check is a sign test, so a common positive
/// factor changes no verdict and no subdivision needs a rational).
#[derive(Clone)]
struct Poly {
    d: [usize; 3],
    c: Vec<BigInt>,
}

impl Poly {
    fn index(&self, i: usize, j: usize, k: usize) -> usize {
        (i * (self.d[1] + 1) + j) * (self.d[2] + 1) + k
    }

    fn zero(d: [usize; 3]) -> Poly {
        Poly {
            d,
            c: vec![BigInt::zero(); (d[0] + 1) * (d[1] + 1) * (d[2] + 1)],
        }
    }

    /// Exact halves along `axis`, both scaled by `2^n` (`n` the degree
    /// along `axis`): de Casteljau with sums instead of means, each level
    /// brought to the common factor by a shift.
    fn halves(&self, axis: usize) -> (Poly, Poly) {
        let n = self.d[axis];
        let (mut left, mut right) = (Poly::zero(self.d), Poly::zero(self.d));
        let others: Vec<usize> = (0..3).filter(|&a| a != axis).collect();
        for x in 0..=self.d[others[0]] {
            for y in 0..=self.d[others[1]] {
                let at = |m: usize| {
                    let mut idx = [0; 3];
                    idx[axis] = m;
                    idx[others[0]] = x;
                    idx[others[1]] = y;
                    idx
                };
                let mut row: Vec<BigInt> = (0..=n)
                    .map(|m| {
                        let i = at(m);
                        self.c[self.index(i[0], i[1], i[2])].clone()
                    })
                    .collect();
                // Level s holds 2^s times the de Casteljau values.
                let mut l = vec![row[0].clone()];
                let mut r = vec![row[n].clone()];
                while row.len() > 1 {
                    row = row.windows(2).map(|w| &w[0] + &w[1]).collect();
                    l.push(row[0].clone());
                    r.push(row[row.len() - 1].clone());
                }
                for m in 0..=n {
                    let i = at(m);
                    let slot = left.index(i[0], i[1], i[2]);
                    left.c[slot] = &l[m] << (n - m);
                    right.c[slot] = &r[n - m] << m;
                }
            }
        }
        (left, right)
    }
}

fn int_binomial(n: usize, k: usize) -> u64 {
    (0..k).fold(1u64, |r, i| r * (n - i) as u64 / (i + 1) as u64)
}

/// Integer tensor polynomial in the scaled Bernstein basis (coefficients
/// times `C(d0,i) C(d1,j) C(d2,k)`, same signs): products are plain
/// convolutions, so the determinant is computed without rationals.
#[derive(Clone)]
struct Scaled {
    d: [usize; 3],
    c: Vec<BigInt>,
}

impl Scaled {
    fn index(d: [usize; 3], i: usize, j: usize, k: usize) -> usize {
        (i * (d[1] + 1) + j) * (d[2] + 1) + k
    }

    fn weight(d: [usize; 3], i: usize, j: usize, k: usize) -> BigInt {
        BigInt::from(int_binomial(d[0], i))
            * BigInt::from(int_binomial(d[1], j))
            * BigInt::from(int_binomial(d[2], k))
    }

    /// From Bernstein coefficients (integers) of degrees `d`.
    fn from_bernstein(d: [usize; 3], b: &[BigInt]) -> Scaled {
        let mut c = Vec::with_capacity(b.len());
        for i in 0..=d[0] {
            for j in 0..=d[1] {
                for k in 0..=d[2] {
                    c.push(&b[Self::index(d, i, j, k)] * Self::weight(d, i, j, k));
                }
            }
        }
        Scaled { d, c }
    }

    /// Partial derivative of a Bernstein polynomial with integer
    /// coefficients `b` of degrees `d`, in the scaled basis.
    fn derivative(d: [usize; 3], b: &[BigInt], axis: usize) -> Scaled {
        let mut nd = d;
        nd[axis] -= 1;
        let n = BigInt::from(d[axis]);
        let mut out = Vec::with_capacity((nd[0] + 1) * (nd[1] + 1) * (nd[2] + 1));
        for i in 0..=nd[0] {
            for j in 0..=nd[1] {
                for k in 0..=nd[2] {
                    let mut hi = [i, j, k];
                    hi[axis] += 1;
                    out.push(
                        (&b[Self::index(d, hi[0], hi[1], hi[2])] - &b[Self::index(d, i, j, k)])
                            * &n,
                    );
                }
            }
        }
        Self::from_bernstein(nd, &out)
    }

    fn product(&self, other: &Scaled) -> Scaled {
        let d = [0, 1, 2].map(|a| self.d[a] + other.d[a]);
        let mut c = vec![BigInt::zero(); (d[0] + 1) * (d[1] + 1) * (d[2] + 1)];
        for i in 0..=self.d[0] {
            for j in 0..=self.d[1] {
                for k in 0..=self.d[2] {
                    let a = &self.c[Self::index(self.d, i, j, k)];
                    if a.is_zero() {
                        continue;
                    }
                    for l in 0..=other.d[0] {
                        for m in 0..=other.d[1] {
                            for n in 0..=other.d[2] {
                                let b = &other.c[Self::index(other.d, l, m, n)];
                                if !b.is_zero() {
                                    c[Self::index(d, i + l, j + m, k + n)] += a * b;
                                }
                            }
                        }
                    }
                }
            }
        }
        Scaled { d, c }
    }

    fn add(&self, other: &Scaled, sign: i32) -> Scaled {
        assert_eq!(self.d, other.d, "terms of equal degrees");
        Scaled {
            d: self.d,
            c: self
                .c
                .iter()
                .zip(&other.c)
                .map(|(a, b)| if sign > 0 { a + b } else { a - b })
                .collect(),
        }
    }

    /// The Bernstein form times the least common multiple of the binomial
    /// weights (a positive integer), for the sign checks and subdivision.
    fn to_poly(&self) -> Poly {
        use num_integer::Integer;
        let d = self.d;
        let mut weights = Vec::with_capacity(self.c.len());
        let mut lcm = BigInt::from(1);
        for i in 0..=d[0] {
            for j in 0..=d[1] {
                for k in 0..=d[2] {
                    let w = Self::weight(d, i, j, k);
                    lcm = lcm.lcm(&w);
                    weights.push(w);
                }
            }
        }
        let c = self
            .c
            .iter()
            .zip(&weights)
            .map(|(v, w)| v * (&lcm / w))
            .collect();
        Poly { d, c }
    }
}

fn det3(a: [&Scaled; 3], b: [&Scaled; 3], c: [&Scaled; 3]) -> Scaled {
    let m = |x: &Scaled, y: &Scaled| x.product(y);
    let t1 = m(a[0], &m(b[1], c[2]).add(&m(b[2], c[1]), -1));
    let t2 = m(a[1], &m(b[0], c[2]).add(&m(b[2], c[0]), -1));
    let t3 = m(a[2], &m(b[0], c[1]).add(&m(b[1], c[0]), -1));
    t1.add(&t2, -1).add(&t3, 1)
}

/// `det` of four homogeneous 4-vectors (rows), by expansion along the
/// first row.
fn det4(rows: [&[Scaled; 4]; 4]) -> Scaled {
    let mut total: Option<Scaled> = None;
    for col in 0..4 {
        let keep: Vec<usize> = (0..4).filter(|&c| c != col).collect();
        let minor = det3(
            [&rows[1][keep[0]], &rows[1][keep[1]], &rows[1][keep[2]]],
            [&rows[2][keep[0]], &rows[2][keep[1]], &rows[2][keep[2]]],
            [&rows[3][keep[0]], &rows[3][keep[1]], &rows[3][keep[2]]],
        );
        let term = rows[0][col].product(&minor);
        total = Some(match total {
            None => term,
            Some(t) => t.add(&term, if col % 2 == 0 { 1 } else { -1 }),
        });
    }
    total.expect("four columns")
}

/// Every closed sub-face of the cell (per axis: low end, high end or free)
/// not contained in a rail carries a positive coefficient; all
/// coefficients are nonnegative.
fn admissible(n: &Poly, rails: &[Rail]) -> bool {
    if n.c.iter().any(|v| v.is_negative()) {
        return false;
    }
    // Per axis: Some(false) low end, Some(true) high end, None free.
    let choices = [Some(false), Some(true), None];
    for a in choices {
        for b in choices {
            for c in choices {
                let face = [a, b, c];
                let inside_rail = rails
                    .iter()
                    .any(|rail| (0..3).all(|x| rail[x].is_none() || rail[x] == face[x]));
                if inside_rail {
                    continue;
                }
                let range = |x: usize| match face[x] {
                    Some(false) => 0..=0,
                    Some(true) => n.d[x]..=n.d[x],
                    None => 0..=n.d[x],
                };
                let positive = range(0).any(|i| {
                    range(1).any(|j| range(2).any(|k| n.c[n.index(i, j, k)].is_positive()))
                });
                if !positive {
                    return false;
                }
            }
        }
    }
    true
}

/// Floating coefficients of `N` and their largest magnitude.

/// Floating coefficients of `N` and their largest magnitude.
fn floats(n: &Poly) -> (Vec<f64>, f64) {
    use num_traits::ToPrimitive;
    // Shifted to the floating range (a common positive factor).
    let bits = n.c.iter().map(BigInt::bits).max().unwrap_or(0);
    let shift = bits.saturating_sub(960);
    let c: Vec<f64> =
        n.c.iter()
            .map(|v| (v >> shift).to_f64().unwrap_or(0.0))
            .collect();
    let scale = c.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    (c, scale)
}

/// Floating value of `N` (coefficients `c`) at the point `t` of the cell.
fn value_at(n: &Poly, c: &[f64], t: [f64; 3]) -> f64 {
    let basis = |d: usize, x: f64| -> Vec<f64> {
        let mut b = vec![1.0];
        for _ in 0..d {
            let mut next = vec![0.0; b.len() + 1];
            for (i, v) in b.iter().enumerate() {
                next[i] += v * (1.0 - x);
                next[i + 1] += v * x;
            }
            b = next;
        }
        b
    };
    let (bu, bv, bw) = (
        basis(n.d[0], t[0]),
        basis(n.d[1], t[1]),
        basis(n.d[2], t[2]),
    );
    let mut value = 0.0f64;
    for i in 0..=n.d[0] {
        for j in 0..=n.d[1] {
            for k in 0..=n.d[2] {
                value += c[n.index(i, j, k)] * bu[i] * bv[j] * bw[k];
            }
        }
    }
    value
}

/// A sampled point (9 per axis, faces included) or a Greville point of a
/// negative coefficient with a clearly negative value: the map folds there.
/// Used only to refuse early (a refusal never needs an exact proof).
/// A sample point where `N` is clearly negative in floating point (the
/// control points' Greville positions, then a 9^3 grid), as exact
/// rationals: a refutation candidate, confirmed exactly by the caller.
fn negative_sample(n: &Poly) -> Option<[Q; 3]> {
    let (c, scale) = floats(n);
    let negative = |t: [f64; 3]| value_at(n, &c, t) < -1e-9 * scale;
    for i in 0..=n.d[0] {
        for j in 0..=n.d[1] {
            for k in 0..=n.d[2] {
                if n.c[n.index(i, j, k)].is_negative() {
                    let at = [i, j, k];
                    let t: [Q; 3] = std::array::from_fn(|a| {
                        Q::new((at[a] as i64).into(), (n.d[a].max(1) as i64).into())
                    });
                    if negative(std::array::from_fn(|a| at[a] as f64 / n.d[a].max(1) as f64)) {
                        return Some(t);
                    }
                }
            }
        }
    }
    for a in 0..9i64 {
        for b in 0..9i64 {
            for e in 0..9i64 {
                if negative([a as f64 / 8.0, b as f64 / 8.0, e as f64 / 8.0]) {
                    let q8 = |v: i64| Q::new(v.into(), 8.into());
                    return Some([q8(a), q8(b), q8(e)]);
                }
            }
        }
    }
    None
}

// At a zero corner a negative first inward coefficient proves a fold.
// Restrict to that edge. After factoring (1-t)^d the linear term in
// r=t/(1-t) is <= -r. The tail is at most 2^d max|c| r² for r <= 1.
// This gives a finite dyadic witness even for a very narrow negative strip.
fn corner_fold(n: &Poly) -> Option<[Q; 3]> {
    let at = |[i, j, k]: [usize; 3]| &n.c[n.index(i, j, k)];
    for mask in 0..8 {
        let corner = std::array::from_fn(|a| if mask & (1 << a) == 0 { 0 } else { n.d[a] });
        if !at(corner).is_zero() {
            continue;
        }
        for a in 0..3 {
            let d = n.d[a];
            if d == 0 {
                continue;
            }
            let edge = |i: usize| {
                let mut p = corner;
                p[a] = if corner[a] == 0 { i } else { d - i };
                at(p)
            };
            if !edge(1).is_negative() {
                continue;
            }
            let bits = (1..=d).map(|i| edge(i).bits() as usize).max()?;
            let den = BigInt::from(1) << (bits + d + 2);
            let step = Q::new(1.into(), den);
            let mut t = corner.map(|i| Q::from_integer(usize::from(i != 0).into()));
            t[a] = if corner[a] == 0 { step } else { &t[a] - step };
            if exact_at(n, &t).is_negative() {
                return Some(t);
            }
        }
    }
    None
}

// Quick necessary tests on both end sections of a treated span. Positive
// weights make oriented neighbour differences positive multiples of the
// true parametric tangents. Use the planar sector only when both tangents
// are horizontal. A tilted section or an overflow needs the full proof.
fn cap_preflight(d: [usize; 3], c: &[[i64; 4]], rails: &[Rail]) -> Option<Verdict> {
    if d.contains(&0) || c.iter().any(|p| p[3] <= 0) {
        return None;
    }
    let stride = [(d[1] + 1) * (d[2] + 1), d[2] + 1, 1];
    let mut collapsed = false;
    for mask in 0..8 {
        let hi: [bool; 3] = std::array::from_fn(|a| mask & (1 << a) != 0);
        let i: usize = (0..3).filter(|&a| hi[a]).map(|a| stride[a] * d[a]).sum();
        let delta = |j: usize| -> [i128; 3] {
            std::array::from_fn(|a| {
                i128::from(c[j][a]) * i128::from(c[i][3])
                    - i128::from(c[i][a]) * i128::from(c[j][3])
            })
        };
        let [u, v, w] = [0, 1, 2].map(|a| {
            if hi[a] {
                delta(i - stride[a]).map(|x| -x)
            } else {
                delta(i + stride[a])
            }
        });
        if u[2] == 0 && v[2] == 0 && w[2] != 0 {
            if let Ok([_, _, area]) = crate::exact::vector::cross3_i128(u, v) {
                if area.signum() * w[2].signum() < 0 {
                    return Some(Verdict::Negative(
                        hi.map(|x| Q::from_integer(i32::from(x).into())),
                    ));
                }
            }
        }
        for (a, t) in [u, v].iter().enumerate() {
            if hi[a] || *t != [0; 3] {
                continue;
            }
            let mut edge = hi.map(Some);
            edge[a] = None;
            if !rails
                .iter()
                .any(|r| (0..3).all(|k| r[k].is_none() || r[k] == edge[k]))
                && (1..=d[a]).all(|k| delta(i + k * stride[a]) == [0; 3])
            {
                collapsed = true;
            }
        }
    }
    collapsed.then_some(Verdict::Inconclusive)
}

pub(crate) fn cap_verdict(d: [usize; 3], c: &[[i64; 4]], rails: &[Rail]) -> Verdict {
    cap_preflight(d, c, rails).unwrap_or_else(|| verdict(d, c, rails))
}

/// Exact value of `N` at a rational point of the cell (Bernstein basis).
fn exact_at(n: &Poly, t: &[Q; 3]) -> Q {
    let basis = |d: usize, x: &Q| -> Vec<Q> {
        let mut b = vec![Q::from_integer(1.into())];
        let one_x = Q::from_integer(1.into()) - x;
        for _ in 0..d {
            let mut next = vec![Q::zero(); b.len() + 1];
            for (i, v) in b.iter().enumerate() {
                next[i] += v * &one_x;
                next[i + 1] += v * x;
            }
            b = next;
        }
        b
    };
    let (bu, bv, bw) = (
        basis(n.d[0], &t[0]),
        basis(n.d[1], &t[1]),
        basis(n.d[2], &t[2]),
    );
    let mut value = Q::zero();
    for i in 0..=n.d[0] {
        for j in 0..=n.d[1] {
            for k in 0..=n.d[2] {
                value += Q::from_integer(n.c[n.index(i, j, k)].clone()) * &bu[i] * &bv[j] * &bw[k];
            }
        }
    }
    value
}

/// Outcome of a cell certificate.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Verdict {
    /// `N > 0` off the declared rails, `N >= 0` on them.
    Certified,
    /// The Jacobian is negative at this point of the cell (exact value).
    Negative([Q; 3]),
    /// Neither proved within `MAX_DEPTH` halvings nor refuted.
    Inconclusive,
}

fn check(n: &Poly, rails: &[Rail], depth: usize, domain: &[[Q; 2]; 3]) -> Verdict {
    // A negative value at a cell corner is a negative Jacobian (exact: the
    // corner coefficient is the value there).
    for i in [0, n.d[0]] {
        for j in [0, n.d[1]] {
            for k in [0, n.d[2]] {
                if n.c[n.index(i, j, k)].is_negative() {
                    let at = [i, j, k];
                    return Verdict::Negative(std::array::from_fn(|a| {
                        domain[a][usize::from(at[a] > 0)].clone()
                    }));
                }
            }
        }
    }
    if admissible(n, rails) {
        return Verdict::Certified;
    }
    if depth == 0 {
        return Verdict::Inconclusive;
    }
    let axis = depth % 3;
    let (a, b) = n.halves(axis);
    let side = |high: bool| -> Vec<Rail> {
        rails
            .iter()
            .filter(|r| r[axis].is_none_or(|h| h == high))
            .copied()
            .collect()
    };
    let mid = (&domain[axis][0] + &domain[axis][1]) / Q::from_integer(2.into());
    let (mut low, mut high) = (domain.clone(), domain.clone());
    low[axis][1] = mid.clone();
    high[axis][0] = mid;
    match check(&a, &side(false), depth - 1, &low) {
        Verdict::Certified => check(&b, &side(true), depth - 1, &high),
        other => other,
    }
}

/// Certify one Bézier cell (`[X, Y, Z, W]` integer controls, last parameter
/// fastest) with zeros admitted only on `rails`.
#[cfg(test)]
pub(crate) fn certify(degrees: [usize; 3], controls: &[[i64; 4]], rails: &[Rail]) -> bool {
    verdict(degrees, controls, rails) == Verdict::Certified
}

/// The certificate of one cell, distinguishing a proven fold (an exact
/// negative value of the Jacobian, with its point) from an incomplete
/// proof.
pub(crate) fn verdict(degrees: [usize; 3], controls: &[[i64; 4]], rails: &[Rail]) -> Verdict {
    if controls.iter().any(|c| c[3] <= 0) {
        return Verdict::Inconclusive;
    }
    let comp: [Vec<BigInt>; 4] =
        std::array::from_fn(|m| controls.iter().map(|c| BigInt::from(c[m])).collect());
    let h: [Scaled; 4] = std::array::from_fn(|m| Scaled::from_bernstein(degrees, &comp[m]));
    let du: [Scaled; 4] = std::array::from_fn(|m| Scaled::derivative(degrees, &comp[m], 0));
    let dv: [Scaled; 4] = std::array::from_fn(|m| Scaled::derivative(degrees, &comp[m], 1));
    let dw: [Scaled; 4] = std::array::from_fn(|m| Scaled::derivative(degrees, &comp[m], 2));
    // det(H_u, H_v, H_w, H) = W^4 J for W > 0 (with H first the sign
    // would be reversed: three row transpositions).
    let n = det4([&du, &dv, &dw, &h]).to_poly();
    if let Some(t) = corner_fold(&n) {
        return Verdict::Negative(t);
    }
    // Floating refutation first (cheap), confirmed exactly; a floating
    // negative that is not exact is reported inconclusive (refused).
    if let Some(t) = negative_sample(&n) {
        return if exact_at(&n, &t).is_negative() {
            Verdict::Negative(t)
        } else {
            Verdict::Inconclusive
        };
    }
    let unit: [[Q; 2]; 3] = std::array::from_fn(|_| [Q::zero(), Q::from_integer(1.into())]);
    match check(&n, rails, MAX_DEPTH, &unit) {
        // Refusal path only: a denser search for an exact negative witness
        // (a thin fold next to a rail escapes the coarse grid).
        Verdict::Inconclusive => {
            dense_negative(&n).map_or(Verdict::Inconclusive, Verdict::Negative)
        }
        other => other,
    }
}

/// An exact negative value of `N` on a 33^3 grid, if any.
fn dense_negative(n: &Poly) -> Option<[Q; 3]> {
    const STEPS: i64 = 32;
    let (c, scale) = floats(n);
    for a in 0..=STEPS {
        for b in 0..=STEPS {
            for e in 0..=STEPS {
                let t = [a, b, e].map(|v| v as f64 / STEPS as f64);
                if value_at(n, &c, t) < -1e-12 * scale {
                    let exact = [a, b, e].map(|v| Q::new(v.into(), STEPS.into()));
                    if exact_at(n, &exact).is_negative() {
                        return Some(exact);
                    }
                }
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn narrow_corner_witness() {
        for a in 0..3 {
            for reverse in [false, true] {
                for bits in 6..18 {
                    let mut n = Poly::zero([2; 3]);
                    for i in 0..3 {
                        let mut p = [0; 3];
                        p[a] = if reverse { 2 - i } else { i };
                        let j = n.index(p[0], p[1], p[2]);
                        n.c[j] = [0, -1, 1 << bits][i].into();
                    }
                    let t = corner_fold(&n).unwrap();
                    assert!(exact_at(&n, &t).is_negative());
                    for c in &mut n.c {
                        if c.is_negative() {
                            *c = BigInt::from(0);
                        }
                    }
                    assert!(corner_fold(&n).is_none());
                }
            }
        }
    }

    fn cube(scale_w: i64, flip: bool) -> Vec<[i64; 4]> {
        let mut out = Vec::new();
        for i in 0..2i64 {
            for j in 0..2i64 {
                for k in 0..2i64 {
                    let x = if flip { 1 - i } else { i };
                    out.push([x * 2 * scale_w, j * 3 * scale_w, k * 5 * scale_w, scale_w]);
                }
            }
        }
        out
    }

    #[test]
    fn cap_preflight_respects_declared_contacts() {
        for weight in 1..=50 {
            let mut c = cube(weight, false);
            assert!(cap_preflight([1; 3], &c, &[]).is_none());
            assert!(matches!(
                cap_preflight([1; 3], &cube(weight, true), &[]),
                Some(Verdict::Negative(_))
            ));
            c[5] = c[1].map(|x| 2 * x);
            assert!(matches!(
                cap_preflight([1; 3], &c, &[]),
                Some(Verdict::Inconclusive)
            ));
            assert!(cap_preflight([1; 3], &c, &[[None, Some(false), Some(true)]]).is_none());
        }
    }

    #[test]
    fn a_box_is_positive_and_its_mirror_is_refused() {
        assert!(certify([1, 1, 1], &cube(1, false), &[]));
        assert!(certify([1, 1, 1], &cube(7, false), &[]));
        assert!(!certify([1, 1, 1], &cube(1, true), &[]));
    }

    #[test]
    fn a_collapsed_edge_is_admitted_only_where_declared() {
        // Prism whose edge u = 0, v = 0 collapses onto... a wedge: the
        // controls (0, 0, k) and (0, 1, k) coincide in x and y at u = 0.
        let mut c = Vec::new();
        for i in 0..2i64 {
            for j in 0..2i64 {
                for k in 0..2i64 {
                    let (x, y) = match (i, j) {
                        (0, _) => (0, 0),
                        (1, 0) => (2, 0),
                        _ => (0, 2),
                    };
                    c.push([x, y, 3 * k, 1]);
                }
            }
        }
        assert!(!certify([1, 1, 1], &c, &[]));
        assert!(certify([1, 1, 1], &c, &[[Some(false), None, None]]));
    }
}
