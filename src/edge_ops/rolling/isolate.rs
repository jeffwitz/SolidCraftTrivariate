//! Parametric interval Newton with a fixed rational preconditioner.
//! No acceptance depends on the accuracy of the Newton starting point.
use super::{
    support::{Face, Jet},
    *,
};
use crate::exact::affine_constraints::System;

type State<T> = [T; 6];
type Matrix<T> = [State<T>; 6];

pub(super) struct Pair {
    pub a: Face,
    pub b: Face,
    pub upper: [bool; 2],
}
struct Equations {
    value: State<I>,
    jac: Matrix<I>,
}
fn center(x: &State<I>) -> V {
    from_fn(|i| x[i + 3].clone())
}
fn two() -> Q {
    Q::from_integer(2.into())
}
impl Equations {
    // At each contact, both tangential derivatives of half the squared
    // distance vanish and that distance squared equals one in radius units.
    fn rows(&mut self, base: usize, j: &Jet, c: &V, axes: [Option<usize>; 2]) {
        let d = j.delta(c);
        let [uu, uv, vv] = j.hessian(&d);
        let neg = -Q::one();
        self.value[base] = j.dot(&d, &j.u).scale(&neg);
        self.value[base + 1] = j.dot(&d, &j.v).scale(&neg);
        self.value[base + 2] = j.norm2(&d).sub(&I::point(Q::one())).scale(&two().recip());
        for (i, column) in axes.into_iter().enumerate() {
            if let Some(k) = column {
                self.jac[base][k] = if i == 0 { uu.clone() } else { uv.clone() };
                self.jac[base + 1][k] = if i == 0 { uv.clone() } else { vv.clone() };
                self.jac[base + 2][k] = self.value[base + i].clone();
            }
        }
        for k in 0..3 {
            self.jac[base][k + 3] = j.u[k].scale(&(-&j.metric[k]));
            self.jac[base + 1][k + 3] = j.v[k].scale(&(-&j.metric[k]));
            self.jac[base + 2][k + 3] = d[k].scale(&j.metric[k]);
        }
    }
    // This approximate inverse is safe only with the full interval test.
    fn preconditioner(&self) -> Result<Matrix<Q>> {
        let mut system = System::<6>::default();
        for (i, row) in self.jac.iter().enumerate() {
            let b = from_fn(|j| if i == j { Q::one() } else { Q::zero() });
            system
                .impose(
                    row.iter()
                        .enumerate()
                        .map(|(k, y)| (k, predict(y.0.clone())))
                        .collect(),
                    b,
                )
                .map_err(|_| "singular two-surface contact system")?;
        }
        system
            .solve(6)
            .try_into()
            .map_err(|_| "invalid contact inverse")
    }
}

// Dyadic rounding only limits predictor cost. The inequalities below use
// the full exact residual, including any error made by this predictor.
fn predict(x: Q) -> Q {
    let factor = Q::from_integer((1_i64 << 40).into());
    (x * &factor).round() / factor
}
fn action(row: &State<Q>, v: &State<I>) -> I {
    I::sum(row.iter().zip(v).map(|(m, a)| a.scale(m)))
}

pub(super) struct Tube {
    pub span: State<I>,
    pub widths: State<Q>,
    pub inverse: Matrix<Q>,
    pub bounds: State<I>,
    pub right: State<I>,
    pub contraction: Q,
}

impl Pair {
    fn system(&self, u: &I, x: &State<I>) -> Result<Equations> {
        let mut eq = Equations {
            value: from_fn(|_| I::zero()),
            jac: from_fn(|_| from_fn(|_| I::zero())),
        };
        let c = center(x);
        eq.rows(0, &self.a.jet([u, &x[0]])?, &c, [None, Some(0)]);
        eq.rows(3, &self.b.jet([&x[1], &x[2]])?, &c, [Some(1), Some(2)]);
        Ok(eq)
    }

    pub(super) fn seed(&self, u: &I) -> Result<(State<Q>, State<Q>)> {
        let ends = self
            .upper
            .map(|b| I::point(if b { Q::one() } else { Q::zero() }));
        let a = self.a.jet([u, &ends[0]])?;
        let b = self.b.jet([u, &ends[1]])?;
        let step = |v: &V| -> Result<Q> {
            let n = v.iter().map(I::abs_max).max().unwrap();
            if n.is_zero() {
                return Err("zero edge tangent");
            }
            Ok(n.recip())
        };
        let scales = [
            step(&a.v)?,
            step(&a.u)?,
            step(&b.v)?,
            Q::one(),
            Q::one(),
            Q::one(),
        ];
        let inward = |i: usize, k: usize| {
            if self.upper[i] {
                -&scales[k]
            } else {
                scales[k].clone()
            }
        };
        let mut x = from_fn(|k| match k {
            0 => &ends[0].0 + inward(0, 0),
            1 => u.0.clone(),
            2 => &ends[1].0 + inward(1, 2),
            _ => &a.p[k - 3].0 + inward(0, 0) * &a.v[k - 3].0 + inward(1, 2) * &b.v[k - 3].0,
        });
        for _ in 0..6 {
            let eq = self.system(u, &x.clone().map(I::point))?;
            let inv = eq.preconditioner()?;
            let y = from_fn(|i| predict(&x[i] - action(&inv[i], &eq.value).0));
            if y == x {
                break;
            }
            x = y;
        }
        Ok((x, scales))
    }

    // For each fixed station the preconditioned iteration maps the closed
    // box strictly inside itself. Its weighted infinity norm is below one.
    pub fn isolate(&self, u: &I, previous: Option<&State<I>>) -> Result<Tube> {
        let mid = I::point((&u.0 + &u.1) / two());
        let (x, scales) = self.seed(&mid)?;
        let point = x.clone().map(I::point);
        let inv = self.system(&mid, &point)?.preconditioner()?;
        let residual = self.system(u, &point)?.value;
        let widths = scales.map(|s| s / Q::from_integer(32.into()));
        let span: State<I> = from_fn(|k| I::around(&x[k], &widths[k]));
        if span[..3]
            .iter()
            .any(|a| !a.0.is_positive() || a.1 >= Q::one())
        {
            return Err("contact tube reaches a trim boundary");
        }
        // At the shared station the whole previous endpoint enclosure
        // must lie in this uniqueness box. Mere overlap is insufficient.
        if let Some(last) = previous {
            if (0..6).any(|i| last[i].0 < span[i].0 || last[i].1 > span[i].1) {
                return Err("unproved rolling branch continuation");
            }
        }
        let end = self.system(&I::point(u.1.clone()), &point)?.value;
        let jac = self.system(u, &span)?.jac;
        let mut contraction = Q::zero();
        let mut bounds = span.clone();
        let mut right = span.clone();
        for i in 0..6 {
            let mut radius = Q::zero();
            for j in 0..6 {
                let col = from_fn(|k| jac[k][j].clone());
                let unit = I::point(if i == j { Q::one() } else { Q::zero() });
                radius += unit.sub(&action(&inv[i], &col)).abs_max() * &widths[j];
            }
            contraction = contraction.max(&radius / &widths[i]);
            let base = I::around(&x[i], &radius);
            bounds[i] = base.sub(&action(&inv[i], &residual)).outward();
            right[i] = base.sub(&action(&inv[i], &end)).outward();
            if bounds[i].0 <= span[i].0 || bounds[i].1 >= span[i].1 || contraction >= Q::one() {
                return Err("contact enclosure inconclusive, shorten the station interval");
            }
        }
        Ok(Tube {
            span,
            widths,
            inverse: inv,
            bounds,
            right,
            contraction,
        })
    }
}
