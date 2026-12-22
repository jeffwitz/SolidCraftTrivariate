//! Exact alternate radial coordinates for a complete family of ruled residuals.
//! No change of the longitudinal or axial parameters is permitted.
use super::{oriented_piece, ruled_extrusion, Curve, CurvedBandRefusal as Error, CurvedPiece, Q};
use crate::exact::{
    bezier::{elevate, multiply_linear},
    projective::primitive_tensor,
};
use num_traits::{One, Zero};

pub(crate) struct Strip<'a> {
    pub id: String,
    pub front: Curve,
    pub back: &'a Curve,
    pub inward: &'a [Q; 3],
}

fn primitive(c: &Curve) -> Result<Curve, Error> {
    if c.len() < 2 || c.iter().any(|h| h[3] <= Q::zero()) {
        return Err(Error::InvalidCurve);
    }
    let (_, net) =
        primitive_tensor([c.len() - 1, 0, 0], c).map_err(|_| Error::ArithmeticOverflow)?;
    if net.iter().any(|h| h[3] <= Q::zero()) {
        return Err(Error::NonPositiveWeight);
    }
    Ok(net)
}

/// Normalize the back curve to the front *at both ends*. The positive
/// linear factor does not change any point of the rational curve.
fn radial_pair(a: &Curve, b: &Curve) -> Result<[Curve; 2], Error> {
    let (a, b) = (primitive(a)?, primitive(b)?);
    let x = &a[0][3] / &b[0][3];
    let y = &a[a.len() - 1][3] / &b[b.len() - 1][3];
    let b = if x == y {
        b.into_iter().map(|h| h.map(|v| v * &x)).collect()
    } else {
        multiply_linear(&b, &x, &y).map_err(|_| Error::ArithmeticOverflow)?
    };
    let p = a.len().max(b.len()) - 1;
    if p == 0 || p > super::MAX_RULED_DEGREE {
        return Err(Error::UnsupportedDegree);
    }
    let raise = |c: Curve| elevate(&c, p).map_err(|_| Error::ArithmeticOverflow);
    Ok([raise(a)?, raise(b)?])
}

fn lift(strip: &Strip<'_>, [a, b]: &[Curve; 2], ratio: &Q) -> Result<CurvedPiece, Error> {
    let mut net = Vec::with_capacity(a.len() * 4);
    for (x, y) in a.iter().zip(b) {
        for h in [x.clone(), y.clone().map(|v| v * ratio)] {
            net.push(h.clone());
            net.push(std::array::from_fn(|k| {
                if k == 3 {
                    h[k].clone()
                } else {
                    &h[k] + &strip.inward[k] * &h[3]
                }
            }));
        }
    }
    oriented_piece(strip.id.clone(), [a.len() - 1, 1, 1], &net)
}

/// Keep the Euclidean chart byte-for-byte whenever it fits. On overflow try
/// one bounded sequence of near-unit ratios (consecutive integers up to the
/// storage bit width). Select only by successful exact whole-family encoding.
/// At a seam the radial map is then r -> lambda*r/(1-r+lambda*r) on both
/// sides. Along the stack, translation preserves primitive weight ratios.
pub(crate) fn build(strips: &[Strip<'_>]) -> Result<Vec<CurvedPiece>, Error> {
    let ordinary: Result<Vec<_>, _> = strips
        .iter()
        .map(|s| {
            ruled_extrusion(
                s.id.clone(),
                &s.front,
                s.back,
                s.inward,
                [Q::zero(), Q::one()],
            )
        })
        .collect();
    if !matches!(ordinary, Err(Error::ArithmeticOverflow)) {
        return ordinary;
    }
    let pairs = strips
        .iter()
        .map(|s| radial_pair(&s.front, s.back))
        .collect::<Result<Vec<_>, _>>()?;
    let ratios = std::iter::once(Q::one()).chain((2..=i64::BITS).flat_map(|d| {
        let r = Q::new((d - 1).into(), d.into());
        [r.clone(), r.recip()]
    }));
    for ratio in ratios {
        let candidate: Result<Vec<_>, _> = strips
            .iter()
            .zip(&pairs)
            .map(|(s, p)| lift(s, p, &ratio))
            .collect();
        if !matches!(candidate, Err(Error::ArithmeticOverflow)) {
            return candidate;
        }
    }
    Err(Error::ArithmeticOverflow)
}

#[cfg(test)]
#[path = "ruled_residual_tests.rs"]
mod tests;
