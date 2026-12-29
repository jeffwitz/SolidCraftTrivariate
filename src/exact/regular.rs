//! Sufficient closed-cube regularity proof on general rational tensor maps.
//! Restrict the original derivative numerators, never local leaf derivatives.
pub(crate) mod hull;
use super::{
    bezier::Q,
    sweep::{Proof, Result},
    tensor_jacobian as jac,
    tensor_subdivision::IntegerNet,
};
use num_traits::{Signed, Zero};

/// With N = W²J, D = det[H_u,H_v,H_w,H], det N = W²D. The three
/// columns of adj(N)^T are pairwise cross products. Bound their lengths
/// by the products of column lengths and use the Frobenius norm twice.
fn enclosure(polys: &[IntegerNet], limit: &Q) -> Option<Proof> {
    let lo = Q::new(polys[0].coeff.iter().min()?.clone(), polys[0].scale.clone());
    let hi = Q::new(polys[0].coeff.iter().max()?.clone(), polys[0].scale.clone());
    let det = Q::new(polys[1].coeff.iter().min()?.clone(), polys[1].scale.clone());
    if !lo.is_positive() || !det.is_positive() {
        return None;
    }
    let [a, b, c]: [Q; 3] = std::array::from_fn(|i| {
        // Bound each component uniformly before summing its square.
        polys[2 + 3 * i..5 + 3 * i]
            .iter()
            .map(|net| {
                let y = net.coeff.iter().map(Signed::abs).max().unwrap();
                Q::new(y, net.scale.clone()).pow(2)
            })
            .sum()
    });
    let k = (&a + &b + &c) * (&a * &b + &a * &c + &b * &c) / (det.pow(2) * lo.pow(4));
    (k <= *limit).then(|| Proof {
        det_lower: det / hi.pow(4),
        kappa2_squared_upper: k,
        leaves: 1,
    })
}

fn proof(p: &[IntegerNet], limit: &Q, depth: usize, fuel: &mut usize) -> Option<Proof> {
    if let Some(b) = enclosure(p, limit) {
        return Some(b);
    }
    if depth == 21 || *fuel == 0 {
        return None;
    }
    *fuel -= 1;
    let axis = [1, 0, 2][depth % 3];
    let mut left = Vec::new();
    let mut right = Vec::new();
    for net in p {
        let (l, r) = net.half(axis).ok()?;
        left.push(l);
        right.push(r);
    }
    let l = proof(&left, limit, depth + 1, fuel)?;
    let r = proof(&right, limit, depth + 1, fuel)?;
    Some(Proof {
        det_lower: l.det_lower.min(r.det_lower),
        kappa2_squared_upper: l.kappa2_squared_upper.max(r.kappa2_squared_upper),
        leaves: l.leaves + r.leaves,
    })
}

pub(crate) fn certify(d: [usize; 3], net: &[[i64; 4]], cap: &Q) -> Result<Proof> {
    if net.iter().any(|h| h[3] <= 0) || cap <= &Q::zero() {
        return Err("invalid rational cell");
    }
    let mut polys = vec![
        (
            d,
            net.iter().map(|h| Q::from_integer(h[3].into())).collect(),
        ),
        jac::homogeneous_jacobian_coefficients(d, net)?,
    ];
    for axis in 0..3 {
        for k in 0..3 {
            polys.push(jac::homogeneous_coordinate_derivative_numerator(
                d, net, k, axis,
            )?);
        }
    }
    let nets = polys.into_iter().map(IntegerNet::from).collect::<Vec<_>>();
    proof(&nets, &(cap * cap), 0, &mut 2048).ok_or("rim closed-cell regularity not proved")
}

/// Separate orientation from the quality budget. The subdivision is a
/// restriction of the determinant numerator on the original closed span.
pub(crate) fn positive(d: [usize; 3], net: &[[i64; 4]]) -> Result<()> {
    fn visit(p: &IntegerNet, depth: usize, fuel: &mut usize) -> bool {
        if p.coeff.iter().all(Signed::is_positive) {
            return true;
        }
        if depth == 0 || *fuel == 0 || p.coeff.iter().all(|c| !c.is_positive()) {
            return false;
        }
        *fuel -= 1;
        let Ok((l, r)) = p.half(depth % 3) else {
            return false;
        };
        visit(&l, depth - 1, fuel) && visit(&r, depth - 1, fuel)
    }
    let p = IntegerNet::from(jac::homogeneous_jacobian_coefficients(d, net)?);
    if net.iter().all(|h| h[3] > 0) && visit(&p, 21, &mut 2048) {
        Ok(())
    } else {
        Err("indeterminate: positive closed-span Jacobian not proved")
    }
}
