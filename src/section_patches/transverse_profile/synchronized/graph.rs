//! Shared sweep coordinate for two independently parameterized polynomial loops.
//! Floating point proposes controls only. A surjective cubic reparameterization
//! and a degree-nine Bernstein enclosure certify each original arc in full.
use super::*;
use crate::exact::{
    bezier::{elevate, evaluate},
    tensor_jacobian::TensorBernstein as B,
};
use crate::tolerance::{APPROX, QUANTUM};
use num_traits::ToPrimitive;

pub(super) struct Branch {
    p: Vec<[Q; 2]>,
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

pub(super) fn branches(p: Vec<[Q; 2]>, id: String) -> Result<Vec<Branch>> {
    if p.len() != 4 {
        return Err("crossing_cubic_required");
    }
    let d: Vec<_> = p.windows(2).map(|w| &w[1][0] - &w[0][0]).collect();
    let mut ts = vec![Q::zero()];
    if d[0].is_zero() || d[2].is_zero() {
        return Err("crossing_stationary_joint");
    }
    if d[0].is_positive() != d[2].is_positive() {
        // Opposite signs imply exactly one root of the quadratic derivative.
        let mut a = Q::zero();
        let mut b = Q::one();
        let net = d.iter().map(|x| [x.clone()]).collect::<Vec<_>>();
        for _ in 0..40 {
            let t = (&a + &b) / Q::from_integer(2.into());
            if evaluate(&net, &t)[0].is_positive() == d[0].is_positive() {
                a = t
            } else {
                b = t
            }
        }
        ts.push(a);
    } else if d[1].is_positive() != d[0].is_positive()
        && !d[1].is_zero()
        && &d[1] * &d[1] >= &d[0] * &d[2]
    {
        return Err("crossing_multiple_turns");
    }
    ts.push(Q::one());
    ts.windows(2)
        .map(|w| {
            let mut t = [w[0].clone(), w[1].clone()];
            let mut range = t.clone().map(|v| mm(real(&evaluate(&p, &v)[0])));
            if range[1] < range[0] {
                range.reverse();
                t.reverse()
            }
            if range[1] == range[0] {
                return Err("crossing_unresolved_span");
            }
            Ok(Branch {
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
fn weights(ts: &[Q; 4]) -> Result<Vec<B>> {
    let t = B::new([3, 0, 0], ts.to_vec())?;
    let s = B::new([3, 0, 0], ts.iter().map(|v| Q::one() - v).collect())?;
    let ss = s.product(&s)?;
    let tt = t.product(&t)?;
    Ok(vec![
        ss.product(&s)?,
        ss.product(&t)?,
        tt.product(&s)?,
        tt.product(&t)?,
    ])
}
impl Branch {
    fn inverse(&self, x: &Q) -> Q {
        for i in 0..2 {
            if *x == self.range[i] {
                return self.t[i].clone();
            }
        }
        let [mut a, mut b] = self.t.clone().map(|v| real(&v));
        let p = self.p.iter().map(|v| real(&v[0])).collect::<Vec<_>>();
        for _ in 0..48 {
            let t = (a + b) / 2.;
            let s = 1. - t;
            let v =
                s * s * s * p[0] + 3. * s * s * t * p[1] + 3. * s * t * t * p[2] + t * t * t * p[3];
            if v < real(x) {
                a = t
            } else {
                b = t
            }
        }
        rounded(a, PARAM_SCALE)
    }

    pub fn fit(&self, x: &[Q; 4], joints: [bool; 2]) -> Result<[Q; 4]> {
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
        let mut y = cubic(at.clone().map(|v| real(&evaluate(&self.p, &v)[1]))).map(mm);
        for (i, j) in [(0, 1), (3, 2)] {
            if !joints[i / 3] || self.range.contains(&x[i]) {
                continue;
            }
            let d = self
                .p
                .windows(2)
                .map(|p| [&p[1][0] - &p[0][0], &p[1][1] - &p[0][1]])
                .collect::<Vec<_>>();
            let [dx, dy] = evaluate(&d, &at[i]);
            if dx.is_zero() {
                return Err("crossing_refine");
            }
            // Dyadic proposal limits growth of homogeneous denominators.
            // The degree-nine enclosure below remains authoritative.
            let slope = rounded(real(&(dy / dx)), 1 << 14);
            y[j] = &y[i] + (&x[j] - &x[i]) * slope;
        }
        let target = elevate(
            &(0..4)
                .map(|i| [x[i].clone(), y[i].clone()])
                .collect::<Vec<_>>(),
            9,
        )?;
        let w = weights(&t)?;
        let bound = Q::new(APPROX.numerator.into(), (2 * APPROX.denominator).into());
        for (i, p) in target.iter().enumerate() {
            for k in 0..2 {
                let exact: Q = (0..4)
                    .map(|j| {
                        &self.p[j][k] * &w[j].values[i] * Q::from_integer([1, 3, 3, 1][j].into())
                    })
                    .sum();
                if (exact - &p[k]).abs() > bound {
                    return Err("crossing_refine");
                }
            }
        }
        Ok(y)
    }
}
