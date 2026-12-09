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

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum CertificateStatus {
    Certified,
    Negative,
    Indeterminate,
}

fn corner_index(n: &Poly, [u, v]: Corner) -> usize {
    (if u { n.p } else { 0 }) * (n.q + 1) + if v { n.q } else { 0 }
}

fn check(n: &Poly, corners: &[Corner], depth: usize) -> CertificateStatus {
    let all_positive = n.c.iter().all(|v| v.is_positive());
    if all_positive {
        return CertificateStatus::Certified;
    }
    let allowed_zeros = corners
        .iter()
        .map(|&corner| corner_index(n, corner))
        .collect::<Vec<_>>();
    if n.c
        .iter()
        .enumerate()
        .all(|(i, v)| v.is_positive() || (allowed_zeros.contains(&i) && v.is_zero()))
    {
        return CertificateStatus::Certified;
    }
    // A negative coefficient at a cell corner is a negative value.
    let corner_coefficients = [0, n.q, n.p * (n.q + 1), n.p * (n.q + 1) + n.q];
    if corner_coefficients.iter().any(|&i| n.c[i].is_negative()) {
        return CertificateStatus::Negative;
    }
    if depth == 0 {
        return CertificateStatus::Indeterminate;
    }
    let axis = depth % 2;
    let (a, b) = n.halves(axis);
    let sub = |first: bool| -> Vec<Corner> {
        corners
            .iter()
            .filter_map(|&[u, v]| {
                let end = if axis == 0 { u } else { v };
                // The corner lies in the second half when its coordinate is 1.
                (end != first).then_some([u, v])
            })
            .collect()
    };
    let left = check(&a, &sub(true), depth - 1);
    let right = check(&b, &sub(false), depth - 1);
    combine(left, right)
}

fn combine(left: CertificateStatus, right: CertificateStatus) -> CertificateStatus {
    match (left, right) {
        (CertificateStatus::Negative, _) | (_, CertificateStatus::Negative) => {
            CertificateStatus::Negative
        }
        (CertificateStatus::Indeterminate, _) | (_, CertificateStatus::Indeterminate) => {
            CertificateStatus::Indeterminate
        }
        _ => CertificateStatus::Certified,
    }
}

/// Certify the planar map of a cell (`u`-major homogeneous net of degrees
/// `[p, q]`), admitting a zero Jacobian at `singular` only.
pub(crate) fn certify(degrees: [usize; 2], net: &[H], singular: Option<Corner>) -> bool {
    let singular = singular.into_iter().collect::<Vec<_>>();
    certify_with_corners(degrees, net, &singular) == CertificateStatus::Certified
}

/// Certify strict positivity of a scalar tensor Bernstein polynomial.
/// Subdivision is exact and bounded; an exhausted proof is indeterminate.
pub(crate) fn certify_scalar_positive(
    degrees: [usize; 2],
    coefficients: &[Q],
) -> CertificateStatus {
    let [p, q] = degrees;
    if coefficients.len() != (p + 1) * (q + 1) {
        return CertificateStatus::Indeterminate;
    }
    check(
        &Poly {
            p,
            q,
            c: coefficients.to_vec(),
        },
        &[],
        MAX_DEPTH,
    )
}

/// Certify strict angular monotonicity of a rational planar Bézier curve
/// about `centre`. Positive weights are assumed and separately certified.
/// The returned sign is the exact sign of `cross(C-centre, C')`.
pub(crate) fn certify_circle_arc_direction(
    controls: &[H],
    centre: &[Q; 2],
    counterclockwise: bool,
) -> CertificateStatus {
    if controls.len() < 2 {
        return CertificateStatus::Indeterminate;
    }
    let p = controls.len() - 1;
    let component = |axis: usize| Poly {
        p,
        q: 0,
        c: controls.iter().map(|h| h[axis].clone()).collect(),
    };
    let (x, y, w) = (component(0), component(1), component(2));
    let relative_x = Poly {
        p,
        q: 0,
        c: controls
            .iter()
            .map(|h| &h[0] - &centre[0] * &h[2])
            .collect(),
    };
    let relative_y = Poly {
        p,
        q: 0,
        c: controls
            .iter()
            .map(|h| &h[1] - &centre[1] * &h[2])
            .collect(),
    };
    let dx = derivative(&x, 0)
        .product(&w)
        .add(&x.product(&derivative(&w, 0)), -1);
    let dy = derivative(&y, 0)
        .product(&w)
        .add(&y.product(&derivative(&w, 0)), -1);
    let mut angular = relative_x.product(&dy).add(&relative_y.product(&dx), -1);
    if !counterclockwise {
        angular
            .c
            .iter_mut()
            .for_each(|value| *value = -value.clone());
    }
    check(&angular, &[], MAX_DEPTH)
}

/// Certify the planar homogeneous map while admitting zeros at any declared
/// set of parameter-cell corners. Every other point must have positive
/// Jacobian numerator.
pub(crate) fn certify_with_corners(
    degrees: [usize; 2],
    net: &[H],
    singular: &[Corner],
) -> CertificateStatus {
    let [p, q] = degrees;
    if p == 0 || q == 0 || net.len() != (p + 1) * (q + 1) {
        return CertificateStatus::Indeterminate;
    }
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

/// Position of a rational planar Bézier piece relative to a closed disk.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Clearance {
    /// Every point of the piece is strictly outside the disk (proven).
    Outside,
    /// A point of the piece lies in the closed disk (exact witness).
    Meets,
    /// Neither proven within `CLEARANCE_DEPTH` subdivisions.
    Inconclusive,
}

/// Subdivision budget of the clearance proof (an exhausted budget is an
/// indeterminate result, never a pass).
const CLEARANCE_DEPTH: usize = 24;

/// Exact clearance of a homogeneous piece `(X, Y, W)` from the closed disk
/// of `centre` and `radius`: the sign of
/// `f = (X - cx W)^2 + (Y - cy W)^2 - r^2 W^2` in the Bernstein basis, with
/// binary subdivision. All coefficients positive proves `f > 0`; a
/// nonpositive end coefficient of a subdivided piece is an exact value
/// `f <= 0` at that parameter.
pub(crate) fn circle_clearance(piece: &[H], centre: &[Q; 2], radius: &Q) -> Clearance {
    let p = piece.len() - 1;
    let comp = |f: &dyn Fn(&H) -> Q| Poly {
        p,
        q: 0,
        c: piece.iter().map(f).collect(),
    };
    let dx = comp(&|h| &h[0] - &centre[0] * &h[2]);
    let dy = comp(&|h| &h[1] - &centre[1] * &h[2]);
    let rw = comp(&|h| radius * &h[2]);
    let f = dx
        .product(&dx)
        .add(&dy.product(&dy), 1)
        .add(&rw.product(&rw), -1);
    clearance(&f, CLEARANCE_DEPTH)
}

fn clearance(f: &Poly, depth: usize) -> Clearance {
    if f.c.iter().all(|v| v.is_positive()) {
        return Clearance::Outside;
    }
    if !f.c[0].is_positive() || !f.c[f.p].is_positive() {
        return Clearance::Meets;
    }
    if depth == 0 {
        return Clearance::Inconclusive;
    }
    let (a, b) = f.halves(0);
    match (clearance(&a, depth - 1), clearance(&b, depth - 1)) {
        (Clearance::Meets, _) | (_, Clearance::Meets) => Clearance::Meets,
        (Clearance::Outside, Clearance::Outside) => Clearance::Outside,
        _ => Clearance::Inconclusive,
    }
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

    #[test]
    fn four_declared_zero_corners_are_certified_but_undeclared_ones_are_not() {
        // Bernstein coefficients of u(1-u) + v(1-v), degree (2, 2).
        let half = Q::new(1.into(), 2.into());
        let axis = [Q::zero(), half, Q::zero()];
        let mut coefficients = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                coefficients.push(&axis[i] + &axis[j]);
            }
        }
        let polynomial = Poly {
            p: 2,
            q: 2,
            c: coefficients,
        };
        let all_corners = [[false, false], [false, true], [true, false], [true, true]];
        assert_eq!(
            check(&polynomial, &all_corners, MAX_DEPTH),
            CertificateStatus::Certified
        );
        assert_eq!(
            check(&polynomial, &[[false, false]], MAX_DEPTH),
            CertificateStatus::Indeterminate
        );
    }

    #[test]
    fn negative_interior_is_distinct_from_an_inconclusive_certificate() {
        let coefficients = (0..9)
            .map(|index| {
                if index == 4 {
                    Q::from_integer((-5).into())
                } else {
                    Q::one()
                }
            })
            .collect::<Vec<_>>();
        assert_eq!(
            check(
                &Poly {
                    p: 2,
                    q: 2,
                    c: coefficients,
                },
                &[],
                MAX_DEPTH,
            ),
            CertificateStatus::Negative
        );
    }

    #[test]
    fn scalar_positive_certificate_subdivides_and_checks_net_shape() {
        let quarter = Q::new(1.into(), 4.into());
        let axis = [quarter.clone(), -quarter, Q::new(1.into(), 4.into())];
        let epsilon = Q::new(1.into(), 16.into());
        let mut coefficients = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                coefficients.push(&axis[i] + &axis[j] + &epsilon);
            }
        }
        assert_eq!(
            certify_scalar_positive([2, 2], &coefficients),
            CertificateStatus::Certified
        );
        assert_eq!(
            certify_scalar_positive([2, 2], &coefficients[..8]),
            CertificateStatus::Indeterminate
        );
        assert_eq!(
            certify_with_corners([0, 1], &[], &[]),
            CertificateStatus::Indeterminate
        );
        assert_eq!(
            certify_with_corners([1, 1], &[h(0, 0)], &[]),
            CertificateStatus::Indeterminate
        );
    }

    #[test]
    fn rational_circle_arc_has_exactly_certified_orientation() {
        // Rational quadratic circle arc from (1, 0) to (-7/25, 24/25).
        let q = |n: i64, d: i64| Q::new(n.into(), d.into());
        let arc = [
            [Q::one(), Q::zero(), Q::one()],
            [q(3, 5), q(4, 5), q(3, 5)],
            [q(-7, 25), q(24, 25), Q::one()],
        ];
        assert_eq!(
            certify_circle_arc_direction(&arc, &[Q::zero(), Q::zero()], true),
            CertificateStatus::Certified
        );
        let reversed = [arc[2].clone(), arc[1].clone(), arc[0].clone()];
        assert_eq!(
            certify_circle_arc_direction(&reversed, &[Q::zero(), Q::zero()], false),
            CertificateStatus::Certified
        );
        assert_eq!(
            certify_circle_arc_direction(&arc, &[Q::zero(), Q::zero()], false),
            CertificateStatus::Negative
        );
    }
}
