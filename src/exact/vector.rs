//! Checked integer vector predicates shared by geometric constructors.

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

/// Encode a rational homogeneous net with one common positive integer gauge.
/// The net is normalized as a whole; individual control weights are preserved.
pub(crate) fn encode_homogeneous_q(
    controls: &[[num_rational::BigRational; 4]],
) -> Result<Vec<[i64; 4]>, &'static str> {
    use num_bigint::BigInt;
    use num_integer::Integer;
    use num_traits::{One, ToPrimitive, Zero};

    if controls.is_empty() || controls.iter().any(|point| point[3] <= Zero::zero()) {
        return Err("rational homogeneous net has no positive weight");
    }
    let denominator = controls
        .iter()
        .flatten()
        .fold(BigInt::one(), |common, value| common.lcm(value.denom()));
    let integers = controls
        .iter()
        .map(|point| {
            let mut out = [0_i128; 4];
            for axis in 0..4 {
                out[axis] = (point[axis].numer() * (&denominator / point[axis].denom()))
                    .to_i128()
                    .ok_or("rational homogeneous net exceeds i128")?;
            }
            Ok(out)
        })
        .collect::<Result<Vec<_>, &'static str>>()?;
    crate::exact::normalize_homogeneous(&integers)?
        .into_iter()
        .map(|point| {
            let mut out = [0_i64; 4];
            for axis in 0..4 {
                out[axis] = i64::try_from(point[axis])
                    .map_err(|_| "rational homogeneous net exceeds i64")?;
            }
            Ok(out)
        })
        .collect()
}
