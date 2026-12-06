//! Exact Jacobian certificate of a rational Bézier volume cell, with zeros
//! admitted only on declared boundary rails.
//!
//! For the homogeneous map `H = (X, Y, Z, W)` (`W > 0`) the Jacobian of
//! `(X/W, Y/W, Z/W)` has the sign of `N = det(H_u, H_v, H_w, H)` (equal to
//! `W^4` times it). `N` is computed exactly in the tensor Bernstein basis.
//! The cell is certified when, after at most `MAX_DEPTH` halvings (cycling
//! through the axes), every leaf has all coefficients positive except
//! coefficients lying on a declared rail of that leaf, which may be zero.
//! Every other Bernstein basis function is positive in the open cell and on
//! the closed cell off the rails, so `N > 0` there.

use crate::exact::bezier::Q;
use num_bigint::BigInt;
use num_traits::{Signed, Zero};

const MAX_DEPTH: usize = 12;

/// A rail: per axis, `Some(false)` (parameter 0), `Some(true)` (parameter
/// 1) or `None` (free). An edge rail fixes two axes.
pub(crate) type Rail = [Option<bool>; 3];

#[derive(Clone)]
struct Poly {
    d: [usize; 3],
    c: Vec<Q>,
}

impl Poly {
    fn index(&self, i: usize, j: usize, k: usize) -> usize {
        (i * (self.d[1] + 1) + j) * (self.d[2] + 1) + k
    }

    fn zero(d: [usize; 3]) -> Poly {
        Poly {
            d,
            c: vec![Q::zero(); (d[0] + 1) * (d[1] + 1) * (d[2] + 1)],
        }
    }

    /// Exact halves along `axis`.
    fn halves(&self, axis: usize) -> (Poly, Poly) {
        let half = Q::new(1.into(), 2.into());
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
                let mut row: Vec<Q> = (0..=n)
                    .map(|m| {
                        let i = at(m);
                        self.c[self.index(i[0], i[1], i[2])].clone()
                    })
                    .collect();
                let mut l = vec![row[0].clone()];
                let mut r = vec![row[n].clone()];
                while row.len() > 1 {
                    row = row.windows(2).map(|w| (&w[0] + &w[1]) * &half).collect();
                    l.push(row[0].clone());
                    r.push(row[row.len() - 1].clone());
                }
                r.reverse();
                for m in 0..=n {
                    let i = at(m);
                    let slot = left.index(i[0], i[1], i[2]);
                    left.c[slot] = l[m].clone();
                    right.c[slot] = r[m].clone();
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

    /// The rational Bernstein form, for the sign checks and subdivision.
    fn to_poly(&self) -> Poly {
        let d = self.d;
        let mut c = Vec::with_capacity(self.c.len());
        for i in 0..=d[0] {
            for j in 0..=d[1] {
                for k in 0..=d[2] {
                    c.push(Q::new(
                        self.c[Self::index(d, i, j, k)].clone(),
                        Self::weight(d, i, j, k),
                    ));
                }
            }
        }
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

fn on_rail(index: [usize; 3], d: [usize; 3], rails: &[Rail]) -> bool {
    rails.iter().any(|rail| {
        (0..3).all(|a| match rail[a] {
            None => true,
            Some(high) => index[a] == if high { d[a] } else { 0 },
        })
    })
}

fn check(n: &Poly, rails: &[Rail], depth: usize) -> bool {
    let mut all_positive = true;
    let mut admissible = true;
    for i in 0..=n.d[0] {
        for j in 0..=n.d[1] {
            for k in 0..=n.d[2] {
                let v = &n.c[n.index(i, j, k)];
                if v.is_positive() {
                    continue;
                }
                all_positive = false;
                if !(v.is_zero() && on_rail([i, j, k], n.d, rails)) {
                    admissible = false;
                }
                // A negative value at a cell corner is a negative Jacobian.
                let corner = [i, j, k].iter().zip(n.d).all(|(&x, d)| x == 0 || x == d);
                if corner && v.is_negative() {
                    return false;
                }
            }
        }
    }
    if all_positive || admissible {
        return true;
    }
    if depth == 0 {
        return false;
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
    check(&a, &side(false), depth - 1) && check(&b, &side(true), depth - 1)
}

/// Certify one Bézier cell (`[X, Y, Z, W]` integer controls, last parameter
/// fastest) with zeros admitted only on `rails`.
pub(crate) fn certify(degrees: [usize; 3], controls: &[[i64; 4]], rails: &[Rail]) -> bool {
    if controls.iter().any(|c| c[3] <= 0) {
        return false;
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
    check(&n, rails, MAX_DEPTH)
}

#[cfg(test)]
mod tests {
    use super::*;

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
