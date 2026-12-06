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
use num_traits::{One, Signed, Zero};

const MAX_DEPTH: usize = 12;

/// A rail: per axis, `Some(false)` (parameter 0), `Some(true)` (parameter
/// 1) or `None` (free). An edge rail fixes two axes.
pub(crate) type Rail = [Option<bool>; 3];

#[derive(Clone)]
struct Poly {
    d: [usize; 3],
    c: Vec<Q>,
}

fn binomial(n: usize, k: usize) -> Q {
    let mut r = Q::one();
    for i in 0..k {
        r = r * Q::from_integer((n - i).into()) / Q::from_integer((i + 1).into());
    }
    r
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

    fn elevated(&self, d: [usize; 3]) -> Poly {
        let mut out = self.clone();
        for axis in 0..3 {
            while out.d[axis] < d[axis] {
                let n = out.d[axis] + 1;
                let mut nd = out.d;
                nd[axis] = n;
                let mut next = Poly::zero(nd);
                for i in 0..=nd[0] {
                    for j in 0..=nd[1] {
                        for k in 0..=nd[2] {
                            let idx = [i, j, k];
                            let m = idx[axis];
                            let a = Q::new((m as i64).into(), (n as i64).into());
                            let mut v = Q::zero();
                            let mut from = idx;
                            if m > 0 {
                                from[axis] = m - 1;
                                v += &a * &out.c[out.index(from[0], from[1], from[2])];
                            }
                            if m < n {
                                from[axis] = m;
                                v += (Q::one() - &a) * &out.c[out.index(from[0], from[1], from[2])];
                            }
                            let slot = next.index(i, j, k);
                            next.c[slot] = v;
                        }
                    }
                }
                out = next;
            }
        }
        out
    }

    fn add(&self, other: &Poly, sign: i32) -> Poly {
        let d = [0, 1, 2].map(|a| self.d[a].max(other.d[a]));
        let (a, b) = (self.elevated(d), other.elevated(d));
        let s = Q::from_integer(sign.into());
        Poly {
            d,
            c: a.c.iter().zip(&b.c).map(|(x, y)| x + &s * y).collect(),
        }
    }

    fn product(&self, other: &Poly) -> Poly {
        let d = [0, 1, 2].map(|a| self.d[a] + other.d[a]);
        let mut out = Poly::zero(d);
        for i in 0..=self.d[0] {
            for j in 0..=self.d[1] {
                for k in 0..=self.d[2] {
                    let a = &self.c[self.index(i, j, k)];
                    if a.is_zero() {
                        continue;
                    }
                    let a = a
                        * binomial(self.d[0], i)
                        * binomial(self.d[1], j)
                        * binomial(self.d[2], k);
                    for l in 0..=other.d[0] {
                        for m in 0..=other.d[1] {
                            for n in 0..=other.d[2] {
                                let b = &other.c[other.index(l, m, n)];
                                if b.is_zero() {
                                    continue;
                                }
                                let b = b
                                    * binomial(other.d[0], l)
                                    * binomial(other.d[1], m)
                                    * binomial(other.d[2], n);
                                let slot = out.index(i + l, j + m, k + n);
                                out.c[slot] += &a * b;
                            }
                        }
                    }
                }
            }
        }
        for i in 0..=d[0] {
            for j in 0..=d[1] {
                for k in 0..=d[2] {
                    let slot = out.index(i, j, k);
                    out.c[slot] /= binomial(d[0], i) * binomial(d[1], j) * binomial(d[2], k);
                }
            }
        }
        out
    }

    fn derivative(&self, axis: usize) -> Poly {
        let n = self.d[axis];
        let mut d = self.d;
        d[axis] = n - 1;
        let mut out = Poly::zero(d);
        let k = Q::from_integer((n as i64).into());
        for i in 0..=d[0] {
            for j in 0..=d[1] {
                for l in 0..=d[2] {
                    let mut hi = [i, j, l];
                    hi[axis] += 1;
                    let v = (&self.c[self.index(hi[0], hi[1], hi[2])]
                        - &self.c[self.index(i, j, l)])
                        * &k;
                    let slot = out.index(i, j, l);
                    out.c[slot] = v;
                }
            }
        }
        out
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

fn det3(a: [&Poly; 3], b: [&Poly; 3], c: [&Poly; 3]) -> Poly {
    let m = |x: &Poly, y: &Poly| x.product(y);
    let t1 = m(a[0], &m(b[1], c[2]).add(&m(b[2], c[1]), -1));
    let t2 = m(a[1], &m(b[0], c[2]).add(&m(b[2], c[0]), -1));
    let t3 = m(a[2], &m(b[0], c[1]).add(&m(b[1], c[0]), -1));
    t1.add(&t2, -1).add(&t3, 1)
}

/// `det` of four homogeneous 4-vectors (rows), by expansion along the
/// homogeneous column.
fn det4(rows: [&[Poly; 4]; 4]) -> Poly {
    let mut total: Option<Poly> = None;
    for col in 0..4 {
        let keep: Vec<usize> = (0..4).filter(|&c| c != col).collect();
        // Expand along row 0.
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
    let comp = |m: usize| Poly {
        d: degrees,
        c: controls
            .iter()
            .map(|c| Q::from_integer(c[m].into()))
            .collect(),
    };
    let h: [Poly; 4] = std::array::from_fn(comp);
    let du: [Poly; 4] = std::array::from_fn(|m| h[m].derivative(0));
    let dv: [Poly; 4] = std::array::from_fn(|m| h[m].derivative(1));
    let dw: [Poly; 4] = std::array::from_fn(|m| h[m].derivative(2));
    // det(H_u, H_v, H_w, H) = W^4 J for W > 0 (with H first the sign
    // would be reversed: three row transpositions).
    let n = det4([&du, &dv, &dw, &h]);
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
