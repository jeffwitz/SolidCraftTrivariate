//! Shared vector operations. Use integer or rational predicates for exact geometry.

use super::bezier::Q;

/// Affine interpolation in Euclidean or homogeneous coordinates.
pub fn lerp<const N: usize>(a: &[Q; N], b: &[Q; N], t: &Q) -> [Q; N] {
    if t.is_zero() {
        return a.clone();
    }
    if t.is_one() {
        return b.clone();
    }
    std::array::from_fn(|i| {
        if a[i] == b[i] {
            a[i].clone()
        } else {
            &a[i] + t * (&b[i] - &a[i])
        }
    })
}

/// Accumulate one homogeneous or Euclidean row without reducing products
/// by zero or one in a sparse tensor stencil.
pub(crate) fn add_scaled<const N: usize>(to: &mut [Q; N], from: &[Q; N], weight: &Q) {
    if weight.is_zero() {
        return;
    }
    let unit = weight.is_one();
    for (x, y) in to.iter_mut().zip(from) {
        if y.is_zero() {
            continue;
        }
        if unit {
            *x += y;
        } else {
            *x += weight * y;
        }
    }
}

pub(crate) fn add3_q(a: &[Q; 3], b: &[Q; 3]) -> [Q; 3] {
    std::array::from_fn(|i| &a[i] + &b[i])
}
pub(crate) fn scale3_q(p: &[Q; 3], s: &Q) -> [Q; 3] {
    std::array::from_fn(|i| &p[i] * s)
}
pub(crate) fn lift3_q(p: &[Q; 3]) -> [Q; 4] {
    [p[0].clone(), p[1].clone(), p[2].clone(), Q::one()]
}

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

/// Checked signed area of the parallelogram spanned by two integer vectors.
pub(crate) fn cross2_i128(a: [i128; 2], b: [i128; 2]) -> Result<i128, &'static str> {
    a[0].checked_mul(b[1])
        .and_then(|value| value.checked_sub(a[1].checked_mul(b[0])?))
        .ok_or("exact vector cross product overflow")
}

/// Compute the exact three-dimensional cross product without wrapping.
pub fn cross3_i128(a: [i128; 3], b: [i128; 3]) -> Result<[i128; 3], &'static str> {
    Ok([
        cross2_i128([a[1], a[2]], [b[1], b[2]])?,
        cross2_i128([a[2], a[0]], [b[2], b[0]])?,
        cross2_i128([a[0], a[1]], [b[0], b[1]])?,
    ])
}

/// Exact scalar product of rational three-vectors.
pub fn dot3_q(a: &[Q; 3], b: &[Q; 3]) -> Q {
    dot3_borrowed(a.each_ref(), b.each_ref())
}

/// Support normals and local frames often select just one coordinate.
/// Keep signed permutation entries in their original reduced gauge.
/// Dense and non-integral frames still use general rational arithmetic.
pub(crate) fn dot3_borrowed(a: [&Q; 3], b: [&Q; 3]) -> Q {
    fn signed(unit: &Q, value: &Q) -> Option<Q> {
        (unit.denom().is_one() && unit.numer().magnitude().is_one()).then(|| {
            if unit.numer().sign() == num_bigint::Sign::Minus {
                -value
            } else {
                value.clone()
            }
        })
    }
    a.into_iter()
        .zip(b)
        .filter(|(x, y)| !x.is_zero() && !y.is_zero())
        .map(|(x, y)| {
            signed(x, y)
                .or_else(|| signed(y, x))
                .unwrap_or_else(|| x * y)
        })
        .reduce(|u, v| u + v)
        .unwrap_or_else(Q::zero)
}

/// Integer determinant of three rows, such as three homogeneous plane points.
pub(crate) fn determinant3([a, b, c]: [&[num_bigint::BigInt; 3]; 3]) -> num_bigint::BigInt {
    &a[0] * (&b[1] * &c[2] - &b[2] * &c[1]) - &a[1] * (&b[0] * &c[2] - &b[2] * &c[0])
        + &a[2] * (&b[0] * &c[1] - &b[1] * &c[0])
}

/// Exact vector product of rational three-vectors.
pub fn cross3_q(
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
    Ok(normalize(integers))
}

// An arc chain can accumulate the product of all successive denominators.
// Give each joint a common integer weight, based only on the two incident
// primitive nets. Equalise scale to within a factor two. A positive linear
// factor preserves the entire trace and its parameter, including all cuts.
pub(crate) fn planar_joint_weights(parts: &[&[[Q; 3]]]) -> Result<Vec<Q>, &'static str> {
    let mut ends = vec![];
    for p in parts {
        let rows: Vec<_> = p
            .iter()
            .map(|[x, y, w]| [x.clone(), y.clone(), Q::zero(), w.clone()])
            .collect();
        let data = primitive_net(&rows).map_err(|e| e.message())?;
        ends.push([data[0][3].clone(), data[data.len() - 1][3].clone()]);
    }
    let n = ends.len();
    let weights: Vec<_> = (0..n)
        .map(|i| ends[i][0].lcm(&ends[(i + n - 1) % n][1]))
        .collect();
    let max = weights.iter().max().ok_or("no joint weights")?;
    let weights: Vec<_> = weights
        .iter()
        .map(|w| Q::from_integer(max.div_ceil(w) * w))
        .collect();
    Ok(weights)
}

fn normalize(integers: Vec<[BigInt; 4]>) -> Vec<[BigInt; 4]> {
    // All weights are positive. As soon as one gcd is one, no later
    // coefficient can have any effect on the primitive gauge.
    let mut word = 0u128;
    let mut entries = integers.iter().flatten();
    let divisor = loop {
        let Some(v) = entries.next() else {
            break BigInt::from(word);
        };
        let Some(n) = v.magnitude().to_u128() else {
            // Widen once, only for a coefficient outside the storage range.
            let mut large = v.gcd(&BigInt::from(word));
            for x in entries {
                if large.is_one() {
                    return integers;
                }
                large = large.gcd(x);
            }
            break large;
        };
        word = word.gcd(&n);
        if word == 1 {
            return integers;
        }
    };
    integers
        .into_iter()
        .map(|p| p.map(|x| x / &divisor))
        .collect()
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

/// The same canonical homogeneous gauge as encode_controls for an
/// already integral sub-net. Avoid the intermediate rational expansion.
pub(crate) fn primitive_lattice<C: Coefficient>(
    controls: impl Iterator<Item = [C; 4]>,
) -> Result<Vec<[C; 4]>, NetError> {
    let v: Vec<_> = controls.map(|h| h.map(Into::<BigInt>::into)).collect();
    if v.is_empty() || v.iter().any(|h| h[3] <= BigInt::zero()) {
        return Err(NetError::InvalidWeights);
    }
    narrow(normalize(v), [0; 3])
}

pub(crate) fn encode_controls<C: Coefficient>(
    controls: &[[num_rational::BigRational; 4]],
    origin: [i64; 3],
) -> Result<Vec<[C; 4]>, NetError> {
    narrow(primitive_net(controls)?, origin)
}

fn narrow<C: Coefficient>(
    data: Vec<[BigInt; 4]>,
    origin: [i64; 3],
) -> Result<Vec<[C; 4]>, NetError> {
    data.into_iter()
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

/// A reusable reference net. Clear each frame's scale only once, then
/// normalize again after transport. General affine maps need not preserve
/// primitivity, so narrowing the local gauge before transport is unsafe.
pub(crate) struct ReferenceNet(Vec<[BigInt; 4]>);

impl ReferenceNet {
    pub(crate) fn new(controls: &[[super::bezier::Q; 4]]) -> Result<Self, NetError> {
        primitive_net(controls).map(Self)
    }

    pub(crate) fn place<C: Coefficient>(
        &self,
        origin: &super::frame::Point3,
        columns: [&super::frame::Point3; 3],
    ) -> Result<Vec<[C; 4]>, NetError> {
        let scale = columns
            .iter()
            .flat_map(|u| u.iter())
            .chain(origin)
            .fold(BigInt::one(), |d, v| d.lcm(v.denom()));
        let integer = |v: &super::bezier::Q| v.numer() * (&scale / v.denom());
        let delta = origin.each_ref().map(integer);
        let linear = columns.map(|u| u.each_ref().map(integer));
        let controls = self
            .0
            .iter()
            .map(|p| {
                let mut out = std::array::from_fn(|i| {
                    if i == 3 {
                        &scale * &p[3]
                    } else {
                        &delta[i] * &p[3]
                    }
                });
                for (v, c) in linear.iter().zip(p) {
                    for (x, a) in out.iter_mut().zip(v) {
                        if !a.is_zero() {
                            *x += a * c;
                        }
                    }
                }
                out
            })
            .collect();
        narrow(normalize(controls), [0; 3])
    }
}

#[cfg(test)]
mod frame_products {
    use super::*;
    use std::array::from_fn;

    #[test]
    fn signed_sparse_and_dense_axes_preserve_arbitrary_width_coordinates() {
        let mut seed = 0x7d80_c3c4_u64;
        let mut q = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let numerator = (BigInt::from(seed as i64) << ((seed >> 57) as usize)) + BigInt::one();
            Q::new(numerator, BigInt::from(seed | 1))
        };
        for _ in 0..50 {
            let frame: [[Q; 3]; 3] = from_fn(|_| from_fn(|_| q()));
            let point = from_fn(|_| q());
            for i in 0..3 {
                for sign in [-1, 0, 1] {
                    let axis = from_fn(|k| Q::from_integer((if k == i { sign } else { 0 }).into()));
                    assert_eq!(dot3_q(&point, &axis), &point[i] * BigInt::from(sign));
                    assert_eq!(dot3_q(&axis, &point), dot3_q(&point, &axis));
                }
                let row = frame.each_ref().map(|v| &v[i]);
                let expected: Q = (0..3).map(|j| &point[j] * row[j]).sum();
                assert_eq!(dot3_borrowed(row, point.each_ref()), expected);
                assert_eq!(dot3_q(&from_fn(|j| row[j].clone()), &point), expected);
            }
        }
    }
}
