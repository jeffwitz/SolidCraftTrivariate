//! Shared sweep coordinate for two independently parameterized NURBS loops.
//! Floating point proposes controls only. A surjective cubic reparameterization
//! and a homogeneous Bernstein enclosure certify each original arc in full.
use super::*;
pub(super) mod circular;
use crate::exact::{
    bezier::{elevate, evaluate},
    tensor_jacobian::TensorBernstein as B,
};
use crate::tolerance::{APPROX, QUANTUM};
use num_traits::ToPrimitive;

pub(super) struct Branch {
    p: Vec<[Q; 3]>,
    pins: [Option<Q>; 2],
    pub id: String,
    pub range: [Q; 2],
    t: [Q; 2],
}
fn real(x: &Q) -> f64 {
    x.to_f64().unwrap_or(f64::NAN)
}
fn rounded(x: f64, den: i128) -> Q {
    Q::new(((x * den as f64).round() as i128).into(), den.into())
}
fn mm(x: f64) -> Q {
    rounded(x, QUANTUM.denominator)
}
const PARAM_SCALE: i128 = 1 << 40;

// A sign change is counted in Bernstein form, including turns of the rational
// coordinate. Isolate all simple crossings before snapping their shared ends.
// Unresolved multiple roots refuse, even if a sample would miss one.
fn roots(net: &[Q], start: i64, level: u32, out: &mut Vec<Q>) -> Result<()> {
    let changes = net
        .iter()
        .filter(|v| !v.is_zero())
        .map(|v| v.is_positive())
        .collect::<Vec<_>>()
        .windows(2)
        .filter(|p| p[0] != p[1])
        .count();
    if changes == 0 {
        return Ok(());
    }
    if level == 40 {
        if changes != 1 {
            return Err("crossing_unresolved_roots");
        }
        out.push(Q::new(start.into(), PARAM_SCALE.into()));
        return Ok(());
    }
    let (a, b) = crate::exact::polynomial::split_bernstein_half(net)?;
    roots(&a, 2 * start, level + 1, out)?;
    if b[0].is_zero() {
        out.push(Q::new((2 * start + 1).into(), (1i64 << (level + 1)).into()));
    }
    roots(&b, 2 * start + 1, level + 1, out)
}

fn turns(p: &[[Q; 3]]) -> Result<Vec<Q>> {
    use crate::exact::polynomial::*;
    let coord = |k: usize| bernstein_to_power(&p.iter().map(|h| h[k].clone()).collect::<Vec<_>>());
    let x = coord(0);
    let w = coord(2);
    let dx = sub(&mul(&derivative(&x), &w), &mul(&x, &derivative(&w)));
    let mut ts = vec![];
    roots(&power_to_bernstein(&dx, degree(&dx))?, 0, 0, &mut ts)?;
    Ok(ts)
}
fn point(p: &[[Q; 3]], t: &Q) -> [Q; 2] {
    let [x, y, w] = evaluate(p, t);
    [x / &w, y / w]
}

pub(super) fn branches(p: Vec<[Q; 3]>, id: String, floor: Option<&Q>) -> Result<Vec<Branch>> {
    let mut ts = turns(&p)?;
    ts.extend([Q::zero(), Q::one()]);
    let mut cuts = vec![];
    if let Some(f) = floor {
        let d = p.iter().map(|h| &h[1] - &h[2] * f).collect::<Vec<_>>();
        if d.iter().all(Zero::is_zero) {
            return Err("crossing_coincident_floor");
        }
        roots(&d, 0, 0, &mut cuts)?;
        ts.extend_from_slice(&cuts);
    }
    ts.sort();
    ts.windows(2)
        .map(|w| {
            let mut t = [w[0].clone(), w[1].clone()];
            let mut range = t.clone().map(|v| mm(real(&point(&p, &v)[0])));
            if range[1] < range[0] {
                range.reverse();
                t.reverse()
            }
            if range[1] == range[0] {
                return Err("crossing_unresolved_span");
            }
            Ok(Branch {
                pins: t
                    .each_ref()
                    .map(|v| floor.filter(|_| cuts.contains(v)).cloned()),
                p: p.clone(),
                range,
                t,
                id: id.clone(),
            })
        })
        .collect()
}

fn cubic([a, b, c, d]: [f64; 4]) -> [f64; 4] {
    [
        a,
        (-5. * a + 18. * b - 9. * c + 2. * d) / 6.,
        (2. * a - 9. * b + 18. * c - 5. * d) / 6.,
        d,
    ]
}
// Bernstein basis of the source span after a cubic parameter change.
// The source degree is independent of the graph degree.
fn weights(ts: &[Q; 4], degree: usize) -> Result<Vec<B>> {
    let t = B::new([3, 0, 0], ts.to_vec())?;
    let s = B::new([3, 0, 0], ts.iter().map(|v| Q::one() - v).collect())?;
    let mut powers = vec![B::new([0; 3], vec![Q::one()])?];
    for i in 0..degree {
        powers.push(powers[i].product(&s)?);
    }
    let mut tj = powers[0].clone();
    let mut basis = vec![];
    for j in 0..=degree {
        let mut term = tj.product(&powers[degree - j])?;
        let factor = crate::exact::polynomial::binomial(degree, j);
        for v in &mut term.values {
            *v *= &factor;
        }
        basis.push(term);
        if j < degree {
            tj = tj.product(&t)?;
        }
    }
    Ok(basis)
}
impl Branch {
    // A positive-weight control polygon ordered along a line traces the
    // entire segment once. Express its ordinate in the new sweep coordinate
    // directly, irrespective of the degree and speed of the source NURBS.
    // Keep fitted junctions whenever a shared endpoint has moved.
    pub(super) fn affine_ordinates(&self, x: &[Q]) -> Option<Vec<Q>> {
        if self.p.iter().any(|v| !v[2].is_positive()) {
            return None;
        }
        let [a, b] = point(&self.p, &self.t[0]);
        let [c, d] = point(&self.p, &self.t[1]);
        if c <= a || a != self.range[0] || c != self.range[1] || x.iter().any(|v| v < &a || v > &c)
        {
            return None;
        }
        for (i, y) in [&b, &d].into_iter().enumerate() {
            if self.pins[i]
                .as_ref()
                .map_or_else(|| mm(real(y)) != *y, |pin| pin != y)
            {
                return None;
            }
        }
        let dx = &c - &a;
        let dy = &d - &b;
        if self
            .p
            .iter()
            .any(|[u, v, w]| (v - &b * w) * &dx != (u - &a * w) * &dy)
        {
            return None;
        }
        let forward = self.t[0] < self.t[1];
        for pair in self.p.windows(2) {
            let [u, _, w] = &pair[0];
            let [v, _, z] = &pair[1];
            if (forward && u * z > v * w) || (!forward && u * z < v * w) {
                return None;
            }
        }
        Some(x.iter().map(|u| &b + (u - &a) * &dy / &dx).collect())
    }

    fn inverse(&self, x: &Q) -> Q {
        for i in 0..2 {
            if *x == self.range[i] {
                return self.t[i].clone();
            }
        }
        let [mut a, mut b] = self.t.clone().map(|v| real(&v));
        let n = self.p.len() - 1;
        let p = self
            .p
            .iter()
            .enumerate()
            .map(|(i, v)| {
                let c = crate::exact::polynomial::binomial(n, i).to_f64().unwrap();
                [real(&v[0]) * c, real(&v[2]) * c]
            })
            .collect::<Vec<_>>();
        let target = real(x);
        for _ in 0..48 {
            let t = (a + b) / 2.;
            let mut value = [0.; 2];
            for (i, h) in p.iter().enumerate() {
                let factor = t.powi(i as i32) * (1. - t).powi((n - i) as i32);
                for k in 0..2 {
                    value[k] += factor * h[k];
                }
            }
            let v = value[0] / value[1];
            if v < target {
                a = t
            } else {
                b = t
            }
        }
        rounded(a, PARAM_SCALE)
    }

    fn parameter(&self, x: &[Q; 4]) -> Result<([Q; 4], [Q; 4])> {
        let at: [Q; 4] = std::array::from_fn(|i| {
            self.inverse(&evaluate(&x.clone().map(|v| [v]), &Q::new(i.into(), 3.into()))[0])
        });
        let mut t = cubic(at.clone().map(|v| real(&v))).map(|v| rounded(v, PARAM_SCALE));
        t[0] = at[0].clone();
        t[3] = at[3].clone();
        if t.windows(2).any(|w| {
            if t[0] < t[3] {
                w[0] > w[1]
            } else {
                w[0] < w[1]
            }
        }) {
            return Err("crossing_refine");
        }
        Ok((at, t))
    }

    pub(super) fn check(&self, x: &[Q; 4], y: &[Q; 4]) -> Result<()> {
        let (_, t) = self.parameter(x)?;
        self.certify(&t, x, y)
    }

    fn slope(&self, t: &Q) -> Option<Q> {
        let d = self
            .p
            .windows(2)
            .map(|p| std::array::from_fn::<_, 3, _>(|k| &p[1][k] - &p[0][k]))
            .collect::<Vec<_>>();
        let [a, b, c] = evaluate(&d, t);
        let [u, v, w] = evaluate(&self.p, t);
        let (dx, dy) = (a * &w - u * &c, b * w - v * c);
        (!dx.is_zero()).then(|| dy / dx)
    }

    fn proposed_slope(&self, t: &Q) -> Option<Q> {
        // A dyadic proposal limits growth. The enclosure remains authoritative.
        self.slope(t).map(|v| rounded(real(&v), 1 << 14))
    }

    // Only the two restrictions of one source, or genuine tangent joins of
    // adjacent arcs. A common entity name or snapped point cannot decide this.
    pub(super) fn continuation(&self, next: &Self, x: &Q) -> Option<Q> {
        if std::ptr::eq(self, next) {
            return self.proposed_slope(&self.inverse(x));
        }
        let (a, b) = (&self.t[1], &next.t[0]);
        if &self.range[1] != x
            || &next.range[0] != x
            || point(&self.p, a) != point(&next.p, b)
            || self.slope(a)? != next.slope(b)?
        {
            return None;
        }
        self.slope(a)
    }

    pub(super) fn check_coupled(&self, x: &[Q; 4], y: &[Q; 4]) -> Result<()> {
        let (_, t) = self.parameter(x)?;
        self.enclose(&t, x, y, 3)
    }

    // Restrict the proof, never the material partition. Use exactly the
    // parameter correspondence of the whole span on both children.
    fn enclose(&self, t: &[Q; 4], x: &[Q; 4], y: &[Q; 4], depth: usize) -> Result<()> {
        match self.certify(t, x, y) {
            Err("crossing_refine") if depth > 0 => {
                let net =
                    std::array::from_fn::<_, 4, _>(|i| [t[i].clone(), x[i].clone(), y[i].clone()]);
                let (l, r) = crate::exact::bezier::split(&net, &Q::new(1.into(), 2.into()));
                for part in [l, r] {
                    let coord = |k: usize| std::array::from_fn(|i| part[i][k].clone());
                    self.enclose(&coord(0), &coord(1), &coord(2), depth - 1)?;
                }
                Ok(())
            }
            result => result,
        }
    }

    pub fn fit(&self, x: &[Q; 4], joints: [bool; 2]) -> Result<[Q; 4]> {
        let (at, t) = self.parameter(x)?;
        let mut y = cubic(at.clone().map(|v| real(&point(&self.p, &v)[1]))).map(mm);
        for (i, j) in [(0, 1), (3, 2)] {
            if let Some(k) = self.range.iter().position(|v| v == &x[i]) {
                if let Some(pin) = &self.pins[k] {
                    y[i] = pin.clone();
                }
            }
            if !joints[i / 3] || self.range.contains(&x[i]) {
                continue;
            }
            let slope = self.proposed_slope(&at[i]).ok_or("crossing_refine")?;
            y[j] = &y[i] + (&x[j] - &x[i]) * slope;
        }
        self.certify(&t, x, &y)?;
        Ok(y)
    }

    fn certify(&self, t: &[Q; 4], x: &[Q; 4], y: &[Q; 4]) -> Result<()> {
        let n = self.p.len() - 1;
        let degree = 3 * n;
        let w = weights(t, n)?;
        let bound = Q::new(APPROX.numerator.into(), (2 * APPROX.denominator).into());
        let compose = |k: usize| {
            (0..=degree)
                .map(|i| {
                    self.p
                        .iter()
                        .zip(&w)
                        .map(|(p, b)| &p[k] * &b.values[i])
                        .sum()
                })
                .collect::<Vec<Q>>()
        };
        // A constant denominator needs no product with the graph.
        if self.p.iter().all(|h| h[2] == Q::one()) {
            for (k, row) in [x, y].into_iter().enumerate() {
                let target = elevate(&row.clone().map(|v| [v]), degree)?;
                if compose(k)
                    .iter()
                    .zip(target)
                    .any(|(a, [b])| (a - b).abs() > bound)
                {
                    return Err("crossing_refine");
                }
            }
        } else {
            // |P(T)-candidate W(T)| <= budget W(T) coefficientwise.
            let den = B::new([degree, 0, 0], compose(2))?;
            let limit = elevate(
                &den.values.iter().map(|v| [v * &bound]).collect::<Vec<_>>(),
                degree + 3,
            )?;
            for (k, row) in [x, y].into_iter().enumerate() {
                let target = den.product(&B::new([3, 0, 0], row.to_vec())?)?;
                let num = elevate(
                    &compose(k).into_iter().map(|v| [v]).collect::<Vec<_>>(),
                    degree + 3,
                )?;
                if num
                    .iter()
                    .zip(target.values)
                    .zip(&limit)
                    .any(|(([a], b), [tol])| &(a - b).abs() > tol)
                {
                    return Err("crossing_refine");
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod affine_tests {
    use super::*;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }

    #[test]
    fn affine_projection_is_independent_of_speed_and_orientation() {
        let p = vec![[0, 1, 1], [3, 5, 3], [6, 6, 2]]
            .into_iter()
            .map(|row| row.map(q))
            .collect::<Vec<_>>();
        let x = [q(0), q(1) / q(4), q(2), q(3)];
        for controls in [p.clone(), p.into_iter().rev().collect()] {
            let mut curve = branches(controls, String::new(), None).unwrap().remove(0);
            let line = curve.affine_ordinates(&x).unwrap();
            assert_eq!(line, [q(1), q(7) / q(6), q(7) / q(3), q(3)]);
            assert_eq!(curve.affine_ordinates(&x[1..3]).unwrap(), line[1..3]);
            assert!(curve.affine_ordinates(&[q(4)]).is_none());
            curve.pins[1] = Some(q(4));
            assert!(curve.affine_ordinates(&x).is_none());
            curve.pins[1] = None;
            curve.range[1] = q(4);
            assert!(curve.affine_ordinates(&x).is_none());
            curve.range[1] = q(3);
            curve.p[1][1] += q(1) / q(1_000_000_000);
            assert!(curve.affine_ordinates(&x).is_none());
            curve.p[1] = [6, 5, 1].map(q);
            assert!(curve.affine_ordinates(&x).is_none());
        }
    }

    #[test]
    fn exact_continuation_across_changes_of_parameter_and_gauge() {
        let arc = |p: [[i64; 3]; 3]| {
            branches(p.map(|row| row.map(q)).to_vec(), "shared".into(), None)
                .unwrap()
                .remove(0)
        };
        let a = arc([[0, 0, 1], [1, 1, 1], [2, 1, 1]]);
        // Opposite orientation and nonconstant weights. The endpoint slope is zero.
        let b = arc([[4, 0, 1], [9, 3, 3], [4, 2, 2]]);
        assert_eq!(a.continuation(&b, &q(2)), Some(q(0)));
        let corner = arc([[2, 1, 1], [3, 2, 1], [4, 0, 1]]);
        assert_eq!(a.continuation(&corner, &q(2)), None);
        let gap = arc([[2, 2, 1], [3, 2, 1], [4, 0, 1]]);
        assert_eq!(a.continuation(&gap, &q(2)), None);
        let vertical = arc([[2, 1, 1], [2, 2, 1], [4, 0, 1]]);
        assert_eq!(a.continuation(&vertical, &q(2)), None);
    }

    #[test]
    fn enclosure_is_a_whole_interval_condition() {
        let a = branches(
            vec![[0, 0, 1].map(q), [3, 0, 1].map(q)],
            "flat".into(),
            None,
        )
        .unwrap()
        .remove(0);
        let x = [0, 1, 2, 3].map(q);
        let t = Q::new(APPROX.numerator.into(), (2 * APPROX.denominator).into());
        // Max of 3u(1-u)^2 is 4/9, so a handle at 2t is safe but 3t is not.
        let y = |k| [q(0), q(k) * &t, q(0), q(0)];
        assert_eq!(a.check(&x, &y(2)), Err("crossing_refine"));
        a.check_coupled(&x, &y(2)).unwrap();
        assert_eq!(a.check_coupled(&x, &y(3)), Err("crossing_refine"));
    }
}
