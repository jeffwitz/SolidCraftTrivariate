//! Planar spectral condition on closed, local unit spans. For N=W²J,
//! |N|_F² / det N = kappa + 1/kappa. All polynomials retain the original
//! span clock, including on the leaves of the Bernstein proof.
pub(crate) mod prism;
use super::vector::{encode_controls, Coefficient};
use super::{
    bezier::Q, sweep::Result, tensor_jacobian::planar::nets, tensor_subdivision::IntegerNet as Net,
};
use num_traits::{Signed, Zero};
#[cfg(test)]
mod reference;

pub(crate) const STORAGE_WIDE: &str = "planar net exceeds selected storage width";

pub(crate) fn limit() -> Q {
    let k = Q::from_integer(crate::tolerance::SHARED_MAX_KAPPA.into());
    &k + k.recip()
}

fn ratio(f: &Net, d: &Net) -> Option<Q> {
    if d.coeff.iter().any(|a| !a.is_positive()) {
        return None;
    }
    // Common positive scales cancel in the comparison. Reduce just
    // the extremal quotient, preserving the original rational bound.
    f.coeff
        .iter()
        .zip(&d.coeff)
        .max_by(|&(a, b), &(c, e)| (a * e).cmp(&(c * b)))
        .map(|(x, y)| Q::new(x * &d.scale, y * &f.scale))
}

fn bound(f: &Net, d: &Net, depth: usize, fuel: &mut usize) -> Result<Q> {
    let upper = ratio(f, d);
    if d.coeff.first().is_none_or(|x| !x.is_positive())
        || d.coeff.last().is_none_or(|x| !x.is_positive())
    {
        return Err("nonpositive planar corner");
    }
    if depth == 0 || *fuel == 0 || upper.as_ref().is_some_and(|x| x <= &limit()) {
        return upper.ok_or("planar orientation indeterminate");
    }
    *fuel -= 1;
    let (l, r) = f.half(depth % 2)?;
    let (a, b) = d.half(depth % 2)?;
    let lo = bound(&l, &a, depth - 1, fuel)?;
    if lo > limit() {
        if let Some(u) = upper {
            return Ok(u);
        }
    }
    Ok(lo.max(bound(&r, &b, depth - 1, fuel)?))
}

fn forms<C: Coefficient + Copy>([a, b]: [usize; 2], points: &[[Q; 3]]) -> Result<(Net, Net, Net)> {
    let net = points
        .iter()
        .map(|[x, y, w]| [x.clone(), y.clone(), Q::zero(), w.clone()])
        .collect::<Vec<_>>();
    let h = encode_controls::<C>(&net, [0; 3]).map_err(|e| match e {
        super::vector::NetError::Overflow
            if std::mem::size_of::<C>() > std::mem::size_of::<i64>() =>
        {
            STORAGE_WIDE
        }
        e => e.message(),
    })?;
    let [mut f, g, _, d, w4] = nets([a, b], &h)?;
    // Both coordinate squares have the same tensor degree and scale.
    debug_assert_eq!(f.scale, g.scale);
    for (x, y) in f.coeff.iter_mut().zip(g.coeff) {
        *x += y;
    }
    Ok((f, d, w4))
}

pub(crate) fn certify_at_width<C: Coefficient + Copy>(
    degrees: [usize; 2],
    points: &[[Q; 3]],
) -> Result<Q> {
    let (f, d, _) = forms::<C>(degrees, points)?;
    bound(&f, &d, 12, &mut 256)
}

/// On a section span, f=||W²J||², d=det(W²J). The spectral norm
/// squared and the inverse spectral norm squared are bounded by
/// f/W⁴ and (f/d)(W⁴/d), respectively. Keep the original clock.
pub(crate) fn sizes([a, b]: [usize; 2], points: &[[Q; 3]]) -> Result<[Q; 2]> {
    let (f, d, w4) = forms::<i64>([a, b], points)?;
    fn visit(f: &Net, d: &Net, w: &Net, depth: usize, fuel: &mut usize) -> Result<[Q; 2]> {
        if let (Some(k), Some(r), Some(m)) = (ratio(f, d), ratio(w, d), ratio(f, w)) {
            return Ok([m, k * r]);
        }
        if depth == 0 || *fuel == 0 {
            return Err("unresolved derivative enclosure");
        }
        *fuel -= 1;
        let (f0, f1) = f.half(depth % 2)?;
        let (d0, d1) = d.half(depth % 2)?;
        let (w0, w1) = w.half(depth % 2)?;
        let [a, b] = visit(&f0, &d0, &w0, depth - 1, fuel)?;
        let [c, e] = visit(&f1, &d1, &w1, depth - 1, fuel)?;
        Ok([a.max(c), b.max(e)])
    }
    visit(&f, &d, &w4, 12, &mut 256)
}
