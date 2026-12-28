//! Closed rational intervals for certified geometric predicates.
use super::bezier::{self, Q};
use num_traits::{Signed, Zero};
use std::array::from_fn;

#[derive(Clone, Debug)]
pub(crate) struct I(pub Q, pub Q);
impl I {
    pub fn point(x: Q) -> Self {
        Self(x.clone(), x)
    }
    // Bound the size of denominators passed to subsequent predicates.
    // Always enlarge, including for negative endpoints.
    pub fn outward(self) -> Self {
        let scale = Q::from_integer((1_u128 << 64).into());
        Self(
            (&self.0 * &scale).floor() / &scale,
            (&self.1 * &scale).ceil() / scale,
        )
    }
    pub fn zero() -> Self {
        Self::point(Q::zero())
    }
    pub fn around(x: &Q, r: &Q) -> Self {
        Self(x - r, x + r)
    }
    pub fn hull<'a>(mut values: impl Iterator<Item = &'a Q>) -> Self {
        let v = values.next().expect("nonempty Bernstein hull");
        let (lo, hi) = values.fold((v, v), |(a, b), c| (a.min(c), b.max(c)));
        Self(lo.clone(), hi.clone())
    }
    pub fn add(&self, b: &Self) -> Self {
        Self(&self.0 + &b.0, &self.1 + &b.1)
    }
    pub fn sub(&self, b: &Self) -> Self {
        Self(&self.0 - &b.1, &self.1 - &b.0)
    }
    pub fn mul(&self, b: &Self) -> Self {
        if self.0 == self.1 {
            return b.scale(&self.0);
        }
        if b.0 == b.1 {
            return self.scale(&b.0);
        }
        Self::hull(
            [
                &self.0 * &b.0,
                &self.0 * &b.1,
                &self.1 * &b.0,
                &self.1 * &b.1,
            ]
            .iter(),
        )
    }
    pub fn scale(&self, k: &Q) -> Self {
        if k.is_negative() {
            Self(k * &self.1, k * &self.0)
        } else {
            Self(k * &self.0, k * &self.1)
        }
    }
    pub fn abs_max(&self) -> Q {
        self.0.abs().max(self.1.abs())
    }
    pub fn square(&self) -> Self {
        let a = &self.0 * &self.0;
        let b = &self.1 * &self.1;
        let l = if self.0.is_positive() {
            a.clone()
        } else if self.1.is_negative() {
            b.clone()
        } else {
            Q::zero()
        };
        Self(l, a.max(b))
    }
    pub fn sum(v: impl Iterator<Item = Self>) -> Self {
        v.fold(Self::zero(), |x, y| x.add(&y))
    }
}

fn line<const N: usize>(net: &[[Q; N]], r: &I) -> Result<Vec<[Q; N]>, &'static str> {
    if r.0 == r.1 {
        Ok(vec![bezier::evaluate(net, &r.0)])
    } else {
        bezier::restrict(net, &r.0, &r.1)
    }
}

/// A point restriction also handles evaluation of an entire isolating
/// box at its midpoint without a different floating-point code path.
pub(crate) fn patch_hull<const N: usize>(
    net: &[[Q; N]],
    shape: [usize; 2],
    uv: [&I; 2],
) -> Result<[I; N], &'static str> {
    if shape.contains(&0) || shape[0].checked_mul(shape[1]) != Some(net.len()) {
        return Err("invalid control hull");
    }
    let rows = net
        .chunks_exact(shape[1])
        .map(|row| line(row, uv[1]))
        .collect::<Result<Vec<_>, _>>()?;
    let mut out = vec![];
    for j in 0..rows[0].len() {
        let col: Vec<_> = rows.iter().map(|r| r[j].clone()).collect();
        out.extend(line(&col, uv[0])?);
    }
    Ok(from_fn(|k| I::hull(out.iter().map(|h| &h[k]))))
}
