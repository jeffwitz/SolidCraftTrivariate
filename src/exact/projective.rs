//! Exact identities and gauge normalization for rational tensor maps.
//!
//! Rational products may multiply an unchanged boundary trace by a positive
//! polynomial. Comparing homogeneous control arrays literally would reject
//! the same map at the same parameters. Coefficient cross-product identities
//! handle arbitrary gauges; optional normalization removes common univariate
//! factors in each tensor direction. Neither operation identifies different
//! parameterizations of the same locus.

use super::polynomial::{bernstein_to_power, common_factor, degree, exact_div, power_to_bernstein};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational as Q;
use num_traits::{One, Signed, ToPrimitive, Zero};

/// Prove equality of complete rational maps at the same parameters by exact
/// Bernstein coefficient identities. Positive weight coefficients establish
/// nonzero denominators on the closed tensor domain. Polynomial gauges may
/// depend on several parameters; no separability assumption is needed.
pub(crate) fn rational_tensor_equal(
    first_degrees: [usize; 3],
    first: &[[Q; 4]],
    second_degrees: [usize; 3],
    second: &[[Q; 4]],
) -> Result<bool, &'static str> {
    use super::tensor_jacobian::TensorBernstein;
    if first.iter().chain(second).any(|p| p[3] <= Q::zero()) {
        return Err("rational tensor comparison requires positive weights");
    }
    let polynomial = |degrees: [usize; 3], net: &[[Q; 4]], component: usize| {
        TensorBernstein::new(degrees, net.iter().map(|p| p[component].clone()).collect())
    };
    let first_weight = polynomial(first_degrees, first, 3)?;
    let second_weight = polynomial(second_degrees, second, 3)?;
    for component in 0..3 {
        let left = polynomial(first_degrees, first, component)?.product(&second_weight)?;
        let right = polynomial(second_degrees, second, component)?.product(&first_weight)?;
        if left.values != right.values {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Cancel common polynomial factors depending on one parameter only. The
/// actual rational tensor map, including its parameter correspondence, stays
/// unchanged. Nonseparable common factors are deliberately left in place.
pub(crate) fn primitive_tensor(
    mut degrees: [usize; 3],
    controls: &[[Q; 4]],
) -> Result<([usize; 3], Vec<[Q; 4]>), &'static str> {
    let count = degrees.iter().try_fold(1usize, |n, d| n.checked_mul(d + 1));
    if count != Some(controls.len()) || controls.is_empty() {
        return Err("invalid projective tensor net");
    }
    let mut net = controls.to_vec();
    for axis in 0..3 {
        (degrees, net) = primitive_axis(degrees, &net, axis)?;
    }
    let weight = &net[0][3];
    if weight.is_zero() {
        return Err("primitive projective tensor has a zero corner denominator");
    }
    if weight.is_negative() {
        for point in &mut net {
            for value in point {
                *value = -value.clone();
            }
        }
    }
    Ok((degrees, net))
}

fn primitive_axis(
    degrees: [usize; 3],
    controls: &[[Q; 4]],
    axis: usize,
) -> Result<([usize; 3], Vec<[Q; 4]>), &'static str> {
    let others: Vec<_> = (0..3).filter(|a| *a != axis).collect();
    let mut polynomials = Vec::new();
    for a in 0..=degrees[others[0]] {
        for b in 0..=degrees[others[1]] {
            for component in 0..4 {
                let mut index = [0; 3];
                index[others[0]] = a;
                index[others[1]] = b;
                let row = (0..=degrees[axis])
                    .map(|k| {
                        index[axis] = k;
                        controls[flat(index, degrees)][component].clone()
                    })
                    .collect::<Vec<_>>();
                polynomials.push(bernstein_to_power(&row));
            }
        }
    }
    let factor = common_factor(&polynomials)?;
    let quotients = polynomials
        .iter()
        .map(|p| exact_div(p, &factor).ok_or("inexact projective factor cancellation"))
        .collect::<Result<Vec<_>, _>>()?;
    let mut output_degrees = degrees;
    output_degrees[axis] = quotients.iter().map(degree).max().unwrap_or(0);
    let count = output_degrees.iter().map(|d| d + 1).product();
    let mut output = vec![std::array::from_fn(|_| Q::zero()); count];
    let mut row = 0;
    for a in 0..=degrees[others[0]] {
        for b in 0..=degrees[others[1]] {
            for component in 0..4 {
                let values = power_to_bernstein(&quotients[row], output_degrees[axis])?;
                row += 1;
                for (k, value) in values.into_iter().enumerate() {
                    let mut index = [0; 3];
                    index[others[0]] = a;
                    index[others[1]] = b;
                    index[axis] = k;
                    output[flat(index, output_degrees)][component] = value;
                }
            }
        }
    }
    Ok((output_degrees, output))
}

/// Canonical primitive face, elevated to the requested common comparison
/// degree. Big rational intermediates prevent spurious elevation overflow.
pub(crate) fn canonical_face(
    degrees: [usize; 2],
    controls: &[[i128; 4]],
    target: usize,
) -> Result<Vec<[i128; 4]>, &'static str> {
    if degrees.iter().any(|d| *d > target) {
        return Err("projective comparison target degree is too small");
    }
    let controls = controls
        .iter()
        .map(|point| point.map(|n| Q::from_integer(n.into())))
        .collect::<Vec<_>>();
    let (degrees, net) = primitive_tensor([degrees[0], degrees[1], 0], &controls)?;
    let mut first = Vec::new();
    for j in 0..=degrees[1] {
        let row: Vec<_> = (0..=degrees[0])
            .map(|i| net[i * (degrees[1] + 1) + j].clone())
            .collect();
        first.push(super::bezier::elevate(&row, target)?);
    }
    let mut output = Vec::new();
    for i in 0..=target {
        let row: Vec<_> = first.iter().map(|column| column[i].clone()).collect();
        output.extend(super::bezier::elevate(&row, target)?);
    }
    encode_canonical(&output)
}

pub(crate) fn canonical_curve(
    controls: &[[i128; 4]],
    target: usize,
) -> Result<Vec<[i128; 4]>, &'static str> {
    let degree = controls
        .len()
        .checked_sub(1)
        .ok_or("empty projective curve")?;
    let face = canonical_face([degree, 0], controls, target)?;
    Ok((0..=target).map(|i| face[i * (target + 1)]).collect())
}

fn encode_canonical(controls: &[[Q; 4]]) -> Result<Vec<[i128; 4]>, &'static str> {
    let denominator = controls
        .iter()
        .flatten()
        .fold(BigInt::one(), |n, v| n.lcm(v.denom()));
    let integers: Vec<_> = controls
        .iter()
        .map(|p| p.clone().map(|v| v.numer() * (&denominator / v.denom())))
        .collect();
    let divisor = integers
        .iter()
        .flatten()
        .fold(BigInt::zero(), |g, n| g.gcd(n));
    if divisor.is_zero() {
        return Err("zero projective comparison net");
    }
    integers
        .iter()
        .map(|p| {
            let mut result = [0; 4];
            for axis in 0..4 {
                result[axis] = (&p[axis] / &divisor)
                    .to_i128()
                    .ok_or("projective comparison exceeds i128")?;
            }
            Ok(result)
        })
        .collect()
}

fn flat([i, j, k]: [usize; 3], degrees: [usize; 3]) -> usize {
    (i * (degrees[1] + 1) + j) * (degrees[2] + 1) + k
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cancels_variable_curve_gauge_without_changing_parameterization() {
        let curve = vec![[1, 0, 0, 1], [1, 1, 0, 1], [0, 2, 0, 2]];
        let q = curve
            .iter()
            .map(|p| p.map(|x| Q::from_integer(x.into())))
            .collect::<Vec<_>>();
        let multiplied =
            super::super::bezier::multiply_linear(&q, &Q::one(), &Q::from_integer(3.into()))
                .unwrap();
        let scaled = encode_canonical(&multiplied).unwrap();
        assert_eq!(
            canonical_curve(&curve, 3).unwrap(),
            canonical_curve(&scaled, 3).unwrap()
        );
        let mut wrong = scaled;
        wrong[1][0] += 1;
        assert_ne!(
            canonical_curve(&curve, 3).unwrap(),
            canonical_curve(&wrong, 3).unwrap()
        );
    }

    #[test]
    fn preserves_nonseparable_rational_weight_variation() {
        let ordinary = vec![[0, 0, 0, 1], [0, 1, 0, 1], [1, 0, 0, 1], [1, 1, 0, 1]];
        let different_map = vec![[0, 0, 0, 1], [0, 1, 0, 1], [1, 0, 0, 1], [2, 2, 0, 2]];
        assert_ne!(
            canonical_face([1, 1], &ordinary, 2).unwrap(),
            canonical_face([1, 1], &different_map, 2).unwrap()
        );
    }
}
