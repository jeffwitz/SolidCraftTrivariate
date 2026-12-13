//! Test-only rational Q2 field on single-span charts in a common homogeneous gauge.
use super::*;
use crate::{exact::bezier::evaluate_tensor, nurbs_body::geometry::stored, nurbs_volume::rational};
use num_rational::BigRational as Q;

pub(super) fn attach(body: &NurbsBody, s: &mut Space) -> Result<Vec<Ratio>> {
    let mut weights = vec![None; s.ndof];
    let mut caches = vec![BTreeMap::new(); body.parents.len()];
    let nets = body
        .parents
        .iter()
        .map(|p| {
            if p.degrees.iter().any(|&d| d > 2)
                || p.shape != p.degrees.map(|d| d + 1)
                || p.domain().map_err(|_| "missing domain")? != [[Ratio::zero(), Ratio::one()]; 3]
            {
                return Err("expected unit Bezier charts of degree at most two");
            }
            Ok(p.controls
                .iter()
                .map(|v| [Q::from_integer(v[3].into())])
                .collect::<Vec<_>>())
        })
        .collect::<Result<Vec<_>>>()?;
    for c in &mut s.cells {
        if c.pole.is_some() {
            return Err("unexpected pole");
        }
        let mut local = [Ratio::zero(); 27];
        for (i, &id) in c.dofs.iter().enumerate() {
            let w = match caches[c.patch].entry(id) {
                std::collections::btree_map::Entry::Occupied(e) => *e.get(),
                std::collections::btree_map::Entry::Vacant(e) => {
                    let x = std::array::from_fn(|a| {
                        let [l, h] = c.domain[a].map(rational);
                        match index(i)[a] {
                            0 => l,
                            2 => h,
                            _ => (l + h) / num_bigint::BigInt::from(2),
                        }
                    });
                    let (v, _) =
                        evaluate_tensor(body.parents[c.patch].degrees, &nets[c.patch], &x)?;
                    *e.insert(stored(&v[0])?)
                }
            };
            if w.numerator() <= 0 || weights[id].replace(w).is_some_and(|old| old != w) {
                return Err("incompatible denominator traces");
            }
            local[i] = w;
        }
        c.shaft_weights = Some(Box::new(local));
    }
    weights
        .into_iter()
        .collect::<Option<_>>()
        .ok_or("missing denominator")
}

pub(super) fn derivative(w: &[Ratio; 27], line: [usize; 3]) -> Result<Ratio> {
    let [a, b, c] = line.map(|i| w[i]);
    b.checked_mul(Ratio::new(4, 1)?)?
        .checked_sub(a.checked_mul(Ratio::new(3, 1)?)?)?
        .checked_sub(c)
}

pub(super) fn quotient(w: &[Ratio; 27], v: &mut [f64], grad: &mut [Vector]) -> Result<()> {
    let w = w.map(val);
    let den: f64 = v.iter().zip(w).map(|(x, y)| x * y).sum();
    if !(den > 0. && den.is_finite()) {
        return Err("invalid denominator");
    }
    let dw: Vector = std::array::from_fn(|a| grad.iter().zip(w).map(|(g, y)| g[a] * y).sum());
    for i in 0..27 {
        let r = w[i] / den;
        grad[i] = std::array::from_fn(|a| r * (grad[i][a] - v[i] * dw[a] / den));
        v[i] *= r;
    }
    Ok(())
}
