//! Planar spectral condition on closed, local unit spans. For N=W²J,
//! |N|_F² / det N = kappa + 1/kappa. All polynomials retain the original
//! span clock, including on the leaves of the Bernstein proof.
pub(crate) mod prism;
use super::vector::{encode_controls, Coefficient};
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

fn forms<C: Coefficient + Copy>(
    [a, b]: [usize; 2],
    points: &[[Q; 3]],
) -> Result<(Net, Net, Vec<[C; 4]>)> {
    let net = points
        .iter()
        .map(|[x, y, w]| [x.clone(), y.clone(), Q::zero(), w.clone()])
        .collect::<Vec<_>>();
    let h = encode_controls::<C>(&net, [0; 3]).map_err(|e| match e {
        super::vector::NetError::Overflow
            if std::mem::size_of::<C>() > std::mem::size_of::<i64>() =>
        {
            "planar net exceeds selected storage width"
        }
        e => e.message(),
    })?;
    let xy = columns([a, b], &h)?;
    let [mut f, g, d] = metrics(&xy)?;
    f.add_signed(&g, 1)?;
    let net = |p: B| Net::from(([4 * a, 4 * b, 0], p.values));
    Ok((net(f), net(d), h))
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
    let (f, d, h) = forms::<i64>([a, b], points)?;
    let w4 = weight_fourth([a, b], &h)?;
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

/// Both L1 and the extrusion test use the *same* W²-scaled planar columns.
fn columns<C: Coefficient + Copy>([a, b]: [usize; 2], h: &[[C; 4]]) -> Result<[B; 4]> {
    let derivative = |axis, k| {
        let (d, v) = jac::homogeneous_coordinate_derivative_numerator([a, b, 0], h, k, axis)?;
        B::new(d, v)
    };
    Ok([
        derivative(0, 0)?,
        derivative(0, 1)?,
        derivative(1, 0)?,
        derivative(1, 1)?,
    ])
}

/// Squared lengths and signed area in one common Bernstein basis.
fn metrics([x, y, u, v]: &[B; 4]) -> Result<[B; 3]> {
    let mut det = x.product(v)?;
    det.add_signed(&y.product(u)?, -1)?;
    // Multiply by the constant one represented at the missing degrees.
    let mut f = x.product(x)?;
    f.add_signed(&y.product(y)?, 1)?;
    let mut g = u.product(u)?;
    g.add_signed(&v.product(v)?, 1)?;
    Ok([
        f.product(&B::new([2, 0, 0], vec![Q::one(); 3])?)?,
        g.product(&B::new([0, 2, 0], vec![Q::one(); 3])?)?,
        det.product(&B::new([1, 1, 0], vec![Q::one(); 4])?)?,
    ])
}
fn weight_fourth<C: Coefficient + Copy>([a, b]: [usize; 2], h: &[[C; 4]]) -> Result<Net> {
    let w = B::new(
        [a, b, 0],
        h.iter().map(|p| Q::from_integer(p[3].into())).collect(),
    )?;
    let w2 = w.product(&w)?;
    Ok(Net::from(([4 * a, 4 * b, 0], w2.product(&w2)?.values)))
}
