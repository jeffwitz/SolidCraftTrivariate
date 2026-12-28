//! Shared vector operations. Use integer or rational predicates for exact geometry.

/// Floating-point scalar product for analysis.
pub fn dot3_f64(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Floating-point vector product for analysis.
pub fn cross3_f64(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Compute the exact three-dimensional cross product without wrapping.
pub fn cross3_i128(a: [i128; 3], b: [i128; 3]) -> Result<[i128; 3], &'static str> {
    Ok([
        a[1].checked_mul(b[2])
            .and_then(|value| value.checked_sub(a[2].checked_mul(b[1])?))
            .ok_or("exact vector cross product overflow")?,
        a[2].checked_mul(b[0])
            .and_then(|value| value.checked_sub(a[0].checked_mul(b[2])?))
            .ok_or("exact vector cross product overflow")?,
        a[0].checked_mul(b[1])
            .and_then(|value| value.checked_sub(a[1].checked_mul(b[0])?))
            .ok_or("exact vector cross product overflow")?,
    ])
}

/// Exact scalar product of rational three-vectors.
pub(crate) fn dot3_q(
    a: &[num_rational::BigRational; 3],
    b: &[num_rational::BigRational; 3],
) -> num_rational::BigRational {
    (0..3).map(|axis| &a[axis] * &b[axis]).sum()
}

/// Exact vector product of rational three-vectors.
pub(crate) fn cross3_q(
    a: &[num_rational::BigRational; 3],
    b: &[num_rational::BigRational; 3],
) -> [num_rational::BigRational; 3] {
    std::array::from_fn(|axis| {
        let next = (axis + 1) % 3;
        let last = (axis + 2) % 3;
        &a[next] * &b[last] - &a[last] * &b[next]
    })
}

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum NetError {
    InvalidWeights,
    Overflow,
}

impl NetError {
    pub(crate) fn message(self) -> &'static str {
        match self {
            Self::InvalidWeights => "rational homogeneous net has no positive weight",
            Self::Overflow => "rational homogeneous net exceeds i64",
        }
    }
}

/// Unique primitive net with positive weights. An integral translation is
/// unimodular in homogeneous space and preserves this gauge exactly.
fn primitive_net(
    controls: &[[num_rational::BigRational; 4]],
) -> Result<Vec<[BigInt; 4]>, NetError> {
    if controls.is_empty() || controls.iter().any(|point| point[3] <= Zero::zero()) {
        return Err(NetError::InvalidWeights);
    }
    let denominator = controls
        .iter()
        .flatten()
        .fold(BigInt::one(), |common, value| common.lcm(value.denom()));
    let integers: Vec<[BigInt; 4]> = controls
        .iter()
        .map(|point| {
            std::array::from_fn(|axis| point[axis].numer() * (&denominator / point[axis].denom()))
        })
        .collect();
    // Homogeneous scale carries no geometry. An arbitrarily large common
    // gauge must be removed before applying the unchanged i64 storage limit.
    let divisor = integers
        .iter()
        .flatten()
        .fold(BigInt::zero(), |g, n| g.gcd(n));
    Ok(integers
        .into_iter()
        .map(|p| p.map(|x| x / &divisor))
        .collect())
}

/// Encode a rational homogeneous net with one common positive integer gauge.
/// The net is normalized as a whole; individual control weights are preserved.
pub(crate) fn encode_homogeneous_q(
    controls: &[[num_rational::BigRational; 4]],
) -> Result<Vec<[i64; 4]>, &'static str> {
    encode_at_origin(controls, [0; 3]).map_err(NetError::message)
}

/// The translation commutes with primitive normalization. Do it on
/// integers so that the accepted range and the actual encoding coincide.
pub(crate) fn encode_at_origin(
    controls: &[[num_rational::BigRational; 4]],
    origin: [i64; 3],
) -> Result<Vec<[i64; 4]>, NetError> {
    encode_controls(controls, origin)
}

/// Storage width is independent of the integer dimensions of a recipe.
/// All intermediate arithmetic uses arbitrary precision before narrowing.
pub trait Coefficient:
    Clone + Ord + Zero + Into<BigInt> + TryFrom<BigInt> + std::str::FromStr + std::fmt::Display
{
}
impl<
        T: Clone + Ord + Zero + Into<BigInt> + TryFrom<BigInt> + std::str::FromStr + std::fmt::Display,
    > Coefficient for T
{
}

pub(crate) fn encode_controls<C: Coefficient>(
    controls: &[[num_rational::BigRational; 4]],
    origin: [i64; 3],
) -> Result<Vec<[C; 4]>, NetError> {
    primitive_net(controls)?
        .into_iter()
        .map(|mut p| {
            if origin != [0; 3] {
                for i in 0..3 {
                    let shift = &p[3] * origin[i];
                    p[i] -= shift;
                }
            }
            let mut out = std::array::from_fn(|_| C::zero());
            for (x, n) in out.iter_mut().zip(p) {
                *x = C::try_from(n).map_err(|_| NetError::Overflow)?;
            }
            Ok(out)
        })
        .collect()
}

/// All integral origins representable in i64 and shared by every supplied
/// primitive net. Positive w gives ceil((x-MAX)/w) <= o <= floor((x-MIN)/w).
pub(crate) struct IntegralOrigins([[i64; 2]; 3]);

impl IntegralOrigins {
    pub(crate) fn new() -> Self {
        Self([[i64::MIN, i64::MAX]; 3])
    }

    pub(crate) fn include(
        &mut self,
        controls: &[[num_rational::BigRational; 4]],
    ) -> Result<(), NetError> {
        for p in primitive_net(controls)? {
            let w = &p[3];
            if w.to_i64().is_none() {
                return Err(NetError::Overflow);
            }
            for ([lo, hi], x) in self.0.iter_mut().zip(&p) {
                let a = (x - i64::MAX).div_ceil(w);
                let b = (x - i64::MIN).div_floor(w);
                *lo = a.max((*lo).into()).to_i64().ok_or(NetError::Overflow)?;
                *hi = b.min((*hi).into()).to_i64().ok_or(NetError::Overflow)?;
                if *lo > *hi {
                    return Err(NetError::Overflow);
                }
            }
        }
        Ok(())
    }

    pub(crate) fn center(&self) -> [i64; 3] {
        self.0.map(|[a, b]| a.midpoint(b))
    }
}

/// Simplify one weighted component in the current gauge. Spend at most
/// half the physical bound per component (up to three components).
/// Prefer the nearest lattice point. If it lies outside the interval,
/// choose the smallest admissible denominator and centre the numerator.
/// The caller must check the common gauge of the whole new net.
pub(crate) fn compact_coordinate(
    x: &super::bezier::Q,
    weight: &super::bezier::Q,
    bound: &super::bezier::Q,
) -> Result<super::bezier::Q, &'static str> {
    use super::bezier::Q;
    use num_traits::{Signed, Zero};
    if weight <= &Q::zero() || bound < &Q::zero() {
        return Err("invalid control interval");
    }
    let radius = bound * weight / Q::from_integer(2.into());
    let nearest = x.round();
    if (x - &nearest).abs() <= radius {
        return Ok(nearest);
    }
    let simple = super::simplest_rational_between(&(x - &radius), &(x + &radius))
        .ok_or("invalid control interval")?;
    let d = Q::from_integer(simple.denom().clone());
    Ok((x * &d).round() / d)
}

#[cfg(test)]
mod storage_tests {
    use super::encode_homogeneous_q;
    use num_bigint::BigInt;
    use num_rational::BigRational as Q;

    #[test]
    fn large_homogeneous_gauge_does_not_change_storable_geometry() {
        let original = [[1_i64, 2, 3, 1], [5, 7, 11, 2]];
        let gauge = Q::new(BigInt::from(10).pow(70), 7.into());
        let scaled: Vec<_> = original
            .iter()
            .map(|p| p.map(|n| Q::from_integer(n.into()) * &gauge))
            .collect();
        assert_eq!(encode_homogeneous_q(&scaled).unwrap(), original);
    }

    #[test]
    fn primitive_coefficients_still_have_to_fit_i64() {
        let net = [[
            Q::from_integer(BigInt::from(i64::MAX) + 1),
            Q::from_integer(0.into()),
            Q::from_integer(0.into()),
            Q::from_integer(1.into()),
        ]];
        assert_eq!(
            encode_homogeneous_q(&net),
            Err("rational homogeneous net exceeds i64")
        );
    }
}
