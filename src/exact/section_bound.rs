//! Planar spectral condition on closed, local unit spans. For N=W²J,
//! |N|_F² / det N = kappa + 1/kappa. All polynomials retain the original
//! span clock, including on the leaves of the Bernstein proof.
use super::{
    bezier::Q,
    sweep::Result,
    tensor_jacobian::{self as jac, TensorBernstein as B},
    tensor_subdivision::IntegerNet as Net,
};
use num_traits::{One, Signed, Zero};

pub(crate) fn limit() -> Q {
    let k = Q::from_integer(crate::tolerance::SHARED_MAX_KAPPA.into());
    &k + k.recip()
}

fn ratio(f: &Net, d: &Net) -> Option<Q> {
    if d.coeff.iter().any(|a| !a.is_positive()) {
        return None;
    }
    f.coeff
        .iter()
        .zip(&d.coeff)
        .map(|(x, y)| Q::new(x * &d.scale, y * &f.scale))
        .max()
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

pub(crate) fn certify([a, b]: [usize; 2], points: &[[Q; 3]]) -> Result<Q> {
    let net = points
        .iter()
        .map(|[x, y, w]| [x.clone(), y.clone(), Q::zero(), w.clone()])
        .collect::<Vec<_>>();
    let h = super::vector::encode_homogeneous_q(&net)?;
    let derivative = |axis, k| {
        let (d, v) = jac::homogeneous_coordinate_derivative_numerator([a, b, 0], &h, k, axis)?;
        B::new(d, v)
    };
    let (x, y, u, v) = (
        derivative(0, 0)?,
        derivative(0, 1)?,
        derivative(1, 0)?,
        derivative(1, 1)?,
    );
    let mut det = x.product(&v)?;
    det.add_signed(&y.product(&u)?, -1)?;
    // Multiply by the constant one represented at the missing degrees.
    let mut f = x.product(&x)?;
    f.add_signed(&y.product(&y)?, 1)?;
    let mut g = u.product(&u)?;
    g.add_signed(&v.product(&v)?, 1)?;
    let mut f = f.product(&B::new([2, 0, 0], vec![Q::one(); 3])?)?;
    f.add_signed(&g.product(&B::new([0, 2, 0], vec![Q::one(); 3])?)?, 1)?;
    let d = det.product(&B::new([1, 1, 0], vec![Q::one(); 4])?)?;
    let net = |p: B| Net::from(([4 * a, 4 * b, 0], p.values));
    bound(&net(f), &net(d), 12, &mut 256)
}
