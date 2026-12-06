//! Exact planar Jacobian certificate of a rational Bézier cell, with an
//! admitted boundary singularity at a designated corner (decision D4).
//!
//! For the homogeneous map `H = (X, Y, W)` (`W > 0`), the sign of the
//! Jacobian is the sign of `N = det(H, H_u, H_v)`. `N` is computed exactly in
//! the Bernstein basis of degree `(3p - 1, 3q - 1)`. The cell is certified
//! when, after at most `MAX_DEPTH` binary subdivisions, every leaf has all
//! coefficients positive, or (for a leaf containing the designated corner)
//! all coefficients nonnegative with zeros only at that corner coefficient.
//! In the latter case `N > 0` on the closed cell except at that corner: every
//! other Bernstein basis function is positive there. A patch corner placed on
//! a smooth boundary point (angle pi) has exactly such a zero.

use super::geometry::H;
use crate::exact::bezier::Q;
use num_traits::{One, Signed, Zero};

const MAX_DEPTH: usize = 8;

/// Tensor Bernstein polynomial, `u`-major coefficients.
#[derive(Clone)]
struct Poly {
    p: usize,
    q: usize,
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
    fn at(&self, i: usize, j: usize) -> &Q {
        &self.c[i * (self.q + 1) + j]
    }

    fn product(&self, other: &Poly) -> Poly {
        let (p, q) = (self.p + other.p, self.q + other.q);
        let mut c = vec![Q::zero(); (p + 1) * (q + 1)];
        for i in 0..=self.p {
            for j in 0..=self.q {
                let a = self.at(i, j) * binomial(self.p, i) * binomial(self.q, j);
                if a.is_zero() {
                    continue;
                }
                for k in 0..=other.p {
                    for l in 0..=other.q {
                        let b = other.at(k, l) * binomial(other.p, k) * binomial(other.q, l);
                        c[(i + k) * (q + 1) + j + l] += &a * b;
                    }
                }
            }
        }
        for i in 0..=p {
            for j in 0..=q {
                c[i * (q + 1) + j] /= binomial(p, i) * binomial(q, j);
            }
        }
        Poly { p, q, c }
    }

    fn add(&self, other: &Poly, sign: i32) -> Poly {
        let (a, b) = (
            self.elevated(other.p.max(self.p), other.q.max(self.q)),
            other.elevated(other.p.max(self.p), other.q.max(self.q)),
        );
        let s = Q::from_integer(sign.into());
        Poly {
            p: a.p,
            q: a.q,
            c: a.c.iter().zip(&b.c).map(|(x, y)| x + &s * y).collect(),
        }
    }

    fn elevated(&self, p: usize, q: usize) -> Poly {
        let mut out = self.clone();
        while out.p < p {
            let n = out.p + 1;
            let mut c = vec![Q::zero(); (n + 1) * (out.q + 1)];
            for i in 0..=n {
                for j in 0..=out.q {
                    let a = Q::new(i.into(), n.into());
                    let mut v = Q::zero();
                    if i > 0 {
                        v += &a * out.at(i - 1, j);
                    }
                    if i < n {
                        v += (Q::one() - &a) * out.at(i, j);
                    }
                    c[i * (out.q + 1) + j] = v;
                }
            }
            out = Poly { p: n, q: out.q, c };
        }
        while out.q < q {
            let n = out.q + 1;
            let mut c = vec![Q::zero(); (out.p + 1) * (n + 1)];
            for i in 0..=out.p {
                for j in 0..=n {
                    let a = Q::new(j.into(), n.into());
                    let mut v = Q::zero();
                    if j > 0 {
                        v += &a * out.at(i, j - 1);
                    }
                    if j < n {
                        v += (Q::one() - &a) * out.at(i, j);
                    }
                    c[i * (n + 1) + j] = v;
                }
            }
            out = Poly { p: out.p, q: n, c };
        }
        out
    }

    /// Exact halves along `axis` (0: u, 1: v).
    fn halves(&self, axis: usize) -> (Poly, Poly) {
        let half = Q::new(1.into(), 2.into());
        let (n, m) = if axis == 0 {
            (self.p, self.q)
        } else {
            (self.q, self.p)
        };
        let get = |a: usize, b: usize| {
            if axis == 0 {
                self.at(a, b).clone()
            } else {
                self.at(b, a).clone()
            }
        };
        let mut left = vec![Vec::new(); m + 1];
        let mut right = vec![Vec::new(); m + 1];
        for b in 0..=m {
            let mut row: Vec<Q> = (0..=n).map(|a| get(a, b)).collect();
            let mut l = vec![row[0].clone()];
            let mut r = vec![row[n].clone()];
            while row.len() > 1 {
                row = row.windows(2).map(|w| (&w[0] + &w[1]) * &half).collect();
                l.push(row[0].clone());
                r.push(row[row.len() - 1].clone());
            }
            r.reverse();
            left[b] = l;
            right[b] = r;
        }
        let build = |rows: &Vec<Vec<Q>>| {
            let mut c = vec![Q::zero(); (self.p + 1) * (self.q + 1)];
            for b in 0..=m {
                for a in 0..=n {
                    let (i, j) = if axis == 0 { (a, b) } else { (b, a) };
                    c[i * (self.q + 1) + j] = rows[b][a].clone();
                }
            }
            Poly {
                p: self.p,
                q: self.q,
                c,
            }
        };
        (build(&left), build(&right))
    }
}

/// Partial derivative along `axis` as a Bernstein polynomial.
fn derivative(f: &Poly, axis: usize) -> Poly {
    if axis == 0 {
        let p = f.p - 1;
        let k = Q::from_integer(f.p.into());
        let c = (0..=p)
            .flat_map(|i| (0..=f.q).map(move |j| (i, j)))
            .map(|(i, j)| (f.at(i + 1, j) - f.at(i, j)) * &k)
            .collect();
        Poly { p, q: f.q, c }
    } else {
        let q = f.q - 1;
        let k = Q::from_integer(f.q.into());
        let c = (0..=f.p)
            .flat_map(|i| (0..=q).map(move |j| (i, j)))
            .map(|(i, j)| (f.at(i, j + 1) - f.at(i, j)) * &k)
            .collect();
        Poly { p: f.p, q, c }
    }
}

/// Corner of the unit cell: `[u end, v end]`, each 0 or 1.
pub(crate) type Corner = [bool; 2];

fn check(n: &Poly, corner: Option<Corner>, depth: usize) -> bool {
    let corner_index =
        corner.map(|[u, v]| (if u { n.p } else { 0 }) * (n.q + 1) + if v { n.q } else { 0 });
    let all_positive = n.c.iter().all(|v| v.is_positive());
    if all_positive {
        return true;
    }
    if let Some(k) = corner_index {
        let ok =
            n.c.iter()
                .enumerate()
                .all(|(i, v)| v.is_positive() || (i == k && v.is_zero()));
        if ok {
            return true;
        }
    }
    // A negative coefficient at a cell corner is a negative value.
    let corners = [0, n.q, n.p * (n.q + 1), n.p * (n.q + 1) + n.q];
    if corners.iter().any(|&i| n.c[i].is_negative()) {
        return false;
    }
    if depth == 0 {
        return false;
    }
    let axis = depth % 2;
    let (a, b) = n.halves(axis);
    let sub = |first: bool| -> Option<Corner> {
        corner.and_then(|[u, v]| {
            let end = if axis == 0 { u } else { v };
            // The corner lies in the second half when its coordinate is 1.
            (end != first).then_some([u, v])
        })
    };
    check(&a, sub(true), depth - 1) && check(&b, sub(false), depth - 1)
}

/// Certify the planar map of a cell (`u`-major homogeneous net of degrees
/// `[p, q]`), admitting a zero Jacobian at `singular` only.
pub(crate) fn certify(degrees: [usize; 2], net: &[H], singular: Option<Corner>) -> bool {
    let [p, q] = degrees;
    let comp = |k: usize| Poly {
        p,
        q,
        c: net.iter().map(|h| h[k].clone()).collect(),
    };
    let (x, y, w) = (comp(0), comp(1), comp(2));
    let (xu, yu, wu) = (derivative(&x, 0), derivative(&y, 0), derivative(&w, 0));
    let (xv, yv, wv) = (derivative(&x, 1), derivative(&y, 1), derivative(&w, 1));
    // det [[X, Y, W], [Xu, Yu, Wu], [Xv, Yv, Wv]]
    let t1 = x.product(&yu.product(&wv).add(&wu.product(&yv), -1));
    let t2 = y.product(&xu.product(&wv).add(&wu.product(&xv), -1));
    let t3 = w.product(&xu.product(&yv).add(&yu.product(&xv), -1));
    let n = t1.add(&t2, -1).add(&t3, 1);
    check(&n, singular, MAX_DEPTH)
}

/// `det(X, Y, Z)` of three homogeneous `(x, y, w)` polynomial vectors.
fn det3(x: &[Poly; 3], y: &[Poly; 3], z: &[Poly; 3]) -> Poly {
    let t1 = x[0].product(&y[1].product(&z[2]).add(&y[2].product(&z[1]), -1));
    let t2 = x[1].product(&y[0].product(&z[2]).add(&y[2].product(&z[0]), -1));
    let t3 = x[2].product(&y[0].product(&z[1]).add(&y[1].product(&z[0]), -1));
    t1.add(&t2, -1).add(&t3, 1)
}

fn scale(p: &Poly, k: &Q) -> Poly {
    Poly {
        p: p.p,
        q: p.q,
        c: p.c.iter().map(|v| v * k).collect(),
    }
}

/// Certify the planar maps `H(s) = base + s shift` for every `s` in
/// `[0, 1]` (one cell, `u`-major nets of degrees `[p, q]`), admitting a zero
/// at `singular` only.
pub(crate) fn certify_family(
    degrees: [usize; 2],
    base: &[H],
    shift: &[H],
    singular: Option<Corner>,
) -> bool {
    certify_families(degrees, base, &[shift], singular)
}

/// Certify the planar maps `H(s) = base + sum_k s_k shift_k` for every `s`
/// in the box `[0, 1]^k` (one cell, `u`-major nets of degrees `[p, q]`),
/// admitting a zero at `singular` only. `N(u, v, s) = det(H, H_u, H_v)` has
/// total degree 3 in `s`; its tensor Bernstein coefficients of degree 3 in
/// each `s_k` are planar polynomials, each certified as in `certify`; when
/// one fails, the box is halved (de Casteljau, cycling through the `s_k`)
/// up to `FAMILY_DEPTH` times per parameter. The box contains every actual
/// combination of the offsets, so the certificate is conservative.
pub(crate) fn certify_families(
    degrees: [usize; 2],
    base: &[H],
    shifts: &[&[H]],
    singular: Option<Corner>,
) -> bool {
    let [p, q] = degrees;
    let k = shifts.len();
    let comp = |net: &[H], m: usize| Poly {
        p,
        q,
        c: net.iter().map(|h| h[m].clone()).collect(),
    };
    let vec = |net: &[H]| [comp(net, 0), comp(net, 1), comp(net, 2)];
    let d = |v: &[Poly; 3], axis: usize| {
        [
            derivative(&v[0], axis),
            derivative(&v[1], axis),
            derivative(&v[2], axis),
        ]
    };
    let rows: Vec<[Poly; 3]> = std::iter::once(base)
        .chain(shifts.iter().copied())
        .map(vec)
        .collect();
    let (du, dv): (Vec<_>, Vec<_>) = rows.iter().map(|r| (d(r, 0), d(r, 1))).unzip();
    // Power coefficients by exponent vector (index 0 is the base row).
    let radix = |e: &[usize]| e.iter().fold(0, |acc, &x| acc * 4 + x);
    let size = 4usize.pow(k as u32);
    let mut power: Vec<Option<Poly>> = vec![None; size];
    for a in 0..=k {
        for b in 0..=k {
            for c in 0..=k {
                let mut e = vec![0; k];
                for i in [a, b, c] {
                    if i > 0 {
                        e[i - 1] += 1;
                    }
                }
                let term = det3(&rows[a], &du[b], &dv[c]);
                let slot = &mut power[radix(&e)];
                *slot = Some(match slot.take() {
                    None => term,
                    Some(t) => t.add(&term, 1),
                });
            }
        }
    }
    let digits = |mut n: usize| {
        let mut e = vec![0; k];
        for x in e.iter_mut().rev() {
            *x = n % 4;
            n /= 4;
        }
        e
    };
    let zero = scale(power[0].as_ref().expect("base term"), &Q::zero());
    // Tensor Bernstein coefficients of degree 3 in each s_k:
    // b_m = sum_{e <= m} prod_k C(m_k, e_k) / C(3, e_k) c_e.
    let bernstein: Vec<Poly> = (0..size)
        .map(|m| {
            let m = digits(m);
            (0..size).fold(zero.clone(), |acc, e| {
                let Some(c) = &power[e] else { return acc };
                let e = digits(e);
                if e.iter().zip(&m).any(|(x, y)| x > y) {
                    return acc;
                }
                let w = e
                    .iter()
                    .zip(&m)
                    .fold(Q::one(), |w, (&x, &y)| w * binomial(y, x) / binomial(3, x));
                acc.add(&scale(c, &w), 1)
            })
        })
        .collect();
    families_check(bernstein, k, singular, FAMILY_DEPTH * k.max(1))
}

/// Halvings of each offset parameter of a section family.
const FAMILY_DEPTH: usize = 4;

fn families_check(b: Vec<Poly>, k: usize, singular: Option<Corner>, depth: usize) -> bool {
    if b.iter().all(|m| check(m, singular, MAX_DEPTH)) {
        return true;
    }
    if depth == 0 || k == 0 {
        return false;
    }
    let axis = depth % k;
    let stride = 4usize.pow((k - 1 - axis) as u32);
    let half = Q::new(1.into(), 2.into());
    let mid = |x: &Poly, y: &Poly| scale(&x.add(y, 1), &half);
    let (mut left, mut right) = (b.clone(), b.clone());
    for start in 0..b.len() {
        if (start / stride) % 4 != 0 {
            continue;
        }
        let mut row: Vec<Poly> = (0..4).map(|l| b[start + l * stride].clone()).collect();
        let mut l = vec![row[0].clone()];
        let mut r = vec![row[3].clone()];
        while row.len() > 1 {
            row = row.windows(2).map(|w| mid(&w[0], &w[1])).collect();
            l.push(row[0].clone());
            r.push(row[row.len() - 1].clone());
        }
        r.reverse();
        for n in 0..4 {
            left[start + n * stride] = l[n].clone();
            right[start + n * stride] = r[n].clone();
        }
    }
    families_check(left, k, singular, depth - 1) && families_check(right, k, singular, depth - 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn h(x: i64, y: i64) -> H {
        [
            Q::from_integer(x.into()),
            Q::from_integer(y.into()),
            Q::one(),
        ]
    }

    /// A unit square shrinking towards its centre stays positive; a shift
    /// that folds it over (beyond its centre) is refused.
    #[test]
    fn section_families_are_certified_for_every_offset() {
        let square = [h(0, 0), h(0, 4), h(4, 0), h(4, 4)];
        let shrink = [h(1, 1), h(1, -1), h(-1, 1), h(-1, -1)];
        assert!(certify_family([1, 1], &square, &shrink, None));
        let fold = [h(3, 3), h(3, -3), h(-3, 3), h(-3, -3)];
        assert!(!certify_family([1, 1], &square, &fold, None));
    }

    /// Two independent offsets: the left half and the right half of a
    /// square each move inwards by a quarter; every combination is
    /// positive. Together with a fold of one side the box is refused.
    #[test]
    fn independent_offsets_are_certified_on_their_box() {
        let square = [h(0, 0), h(0, 4), h(4, 0), h(4, 4)];
        let left = [h(1, 0), h(1, 0), h(0, 0), h(0, 0)];
        let right = [h(0, 0), h(0, 0), h(-1, 0), h(-1, 0)];
        assert!(certify_families([1, 1], &square, &[&left, &right], None));
        let fold = [h(0, 0), h(0, 0), h(-5, 0), h(-5, 0)];
        assert!(!certify_families([1, 1], &square, &[&left, &fold], None));
    }

    #[test]
    fn a_square_is_positive_and_a_mirror_is_refused() {
        let square = [h(0, 0), h(0, 1), h(1, 0), h(1, 1)];
        assert!(certify([1, 1], &square, None));
        let mirror = [h(0, 0), h(1, 0), h(0, 1), h(1, 1)];
        assert!(!certify([1, 1], &mirror, None));
    }

    /// The patch corner (0, 0) lies in the middle of a straight side: the
    /// sides u = 0 and v = 0 leave it in opposite directions (angle pi). The
    /// Jacobian vanishes there only; admitted when designated.
    #[test]
    fn a_flat_corner_is_admitted_only_where_designated() {
        // u-major degree (2, 1): v = 0 row runs from (0,0) to (2,0),
        // u = 0 column runs from (0,0) to (-2,0)... use a half disk-like map.
        let net = [h(0, 0), h(-2, 0), h(1, 0), h(-2, 2), h(2, 0), h(2, 2)];
        assert!(!certify([2, 1], &net, None));
        assert!(certify([2, 1], &net, Some([false, false])));
        assert!(!certify([2, 1], &net, Some([true, true])));
    }
}
