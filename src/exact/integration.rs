//! Rational enclosures for geometric reports; no sampled value is a proof.

use super::polynomial::{degree, power_to_bernstein, split_bernstein_half, Polynomial};
use num_bigint::BigInt;
use num_rational::BigRational as Q;
use num_traits::{One, Signed, Zero};

/// A fixed-denominator representative and outward absolute error for an
/// exact interval. The error includes rounding of the representative.
pub(crate) fn report_interval(
    lower: &Q,
    upper: &Q,
    denominator: i128,
) -> Result<[crate::constraint_system::Ratio; 2], &'static str> {
    use num_integer::Integer;
    use num_traits::ToPrimitive;
    if lower > upper || denominator <= 0 {
        return Err("invalid report interval");
    }
    let d = BigInt::from(denominator);
    let center = (lower + upper) / Q::from_integer(2.into());
    let two = BigInt::from(2);
    let numerator =
        (center.numer() * &d * &two + center.denom()).div_floor(&(center.denom() * &two));
    let stored = Q::new(numerator.clone(), d.clone());
    let error = (&stored - lower).abs().max((upper - &stored).abs());
    let bound = (error.numer() * &d).div_ceil(error.denom());
    let ratio = |n: BigInt| {
        crate::constraint_system::Ratio::new(
            n.to_i128().ok_or("report numerator exceeds i128")?,
            denominator,
        )
    };
    Ok([ratio(numerator)?, ratio(bound)?])
}

/// Bound the integral of a rational function on [0,1]. Subdivision improves
/// the enclosure, while every accepted leaf uses exact Bernstein bounds on
/// the strictly positive denominator. Signed numerator coefficients are
/// integrated separately, retaining the exact integral of each basis function.
pub(crate) fn rational_integral_bounds(
    numerator: &Polynomial,
    denominator: &Polynomial,
    depth: usize,
) -> Result<(Q, Q), &'static str> {
    if depth > 12 {
        return Err("rational integration subdivision budget exceeded");
    }
    if denominator.first().is_some_and(Signed::is_positive)
        && denominator[1..].iter().all(Zero::is_zero)
    {
        // With a constant denominator every Bernstein leaf gives exactly
        // this antiderivative. Subdivision cannot tighten a point interval.
        let value: Q = numerator
            .iter()
            .enumerate()
            .map(|(k, p)| p / Q::from_integer((k + 1).into()))
            .sum::<Q>()
            / &denominator[0];
        return Ok((value.clone(), value));
    }
    let n = power_to_bernstein(numerator, degree(numerator))?;
    let d = power_to_bernstein(denominator, degree(denominator))?;
    integral_node(&n, &d, depth)
}

fn integral_node(n: &[Q], d: &[Q], depth: usize) -> Result<(Q, Q), &'static str> {
    if depth > 0 {
        let (nl, nr) = split_bernstein_half(n)?;
        let (dl, dr) = split_bernstein_half(d)?;
        let (lo1, hi1) = integral_node(&nl, &dl, depth - 1)?;
        let (lo2, hi2) = integral_node(&nr, &dr, depth - 1)?;
        let two = Q::from_integer(2.into());
        return Ok(((lo1 + lo2) / &two, (hi1 + hi2) / two));
    }
    let lower = d
        .iter()
        .min()
        .ok_or("empty rational integration denominator")?;
    let upper = d
        .iter()
        .max()
        .ok_or("empty rational integration denominator")?;
    if lower <= &Q::zero() {
        return Err("rational integration denominator is not certified positive");
    }
    let positive = n.iter().filter(|x| x.is_positive()).cloned().sum::<Q>();
    let negative = n.iter().filter(|x| x.is_negative()).cloned().sum::<Q>();
    let count = Q::from_integer(n.len().into());
    Ok((
        (&positive / upper + &negative / lower) / &count,
        (positive / lower + negative / upper) / count,
    ))
}

/// Machin's identity, with rational alternating-series remainder bounds.
pub(crate) fn pi_interval() -> (Q, Q) {
    let (a_lower, a_upper) = arctan_interval(5, 24);
    let (b_lower, b_upper) = arctan_interval(239, 8);
    (
        Q::from_integer(16.into()) * a_lower - Q::from_integer(4.into()) * b_upper,
        Q::from_integer(16.into()) * a_upper - Q::from_integer(4.into()) * b_lower,
    )
}

fn arctan_interval(reciprocal: u32, even_last: u32) -> (Q, Q) {
    (
        arctan_partial(reciprocal, even_last - 1),
        arctan_partial(reciprocal, even_last),
    )
}

fn arctan_partial(reciprocal: u32, last: u32) -> Q {
    let mut sum = Q::zero();
    for index in 0..=last {
        let exponent = 2 * index + 1;
        let denominator = BigInt::from(reciprocal).pow(exponent) * BigInt::from(exponent);
        let term = Q::new(BigInt::one(), denominator);
        if index % 2 == 0 {
            sum += term;
        } else {
            sum -= term;
        }
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn outward_report_rounding_contains_signed_intervals() {
        for (lower, upper) in [(1, 2), (-2, -1), (-1, 1), (-3, -3), (3, 3)] {
            let lower = Q::new(lower.into(), 6.into());
            let upper = Q::new(upper.into(), 6.into());
            let [center, error] = report_interval(&lower, &upper, 10).unwrap();
            let exact = |r: crate::constraint_system::Ratio| {
                Q::new(r.numerator().into(), r.denominator().into())
            };
            let (center, error) = (exact(center), exact(error));
            assert!(&center - &error <= lower);
            assert!(&center + &error >= upper);
            assert!(error >= Q::zero());
        }
        assert!(report_interval(&Q::one(), &Q::zero(), 10).is_err());
        assert!(report_interval(&Q::zero(), &Q::one(), 0).is_err());
    }

    #[test]
    fn polynomial_integral_is_exact_for_signed_coefficients_at_every_depth() {
        let q = |n: i64| Q::from_integer(n.into());
        let p = vec![q(-1), q(3), q(-2)];
        let denominator = vec![q(2), q(0)];
        let expected = Q::new((-1).into(), 12.into());
        for depth in [0, 4, 12] {
            assert_eq!(
                rational_integral_bounds(&p, &denominator, depth).unwrap(),
                (expected.clone(), expected.clone())
            );
        }
        assert!(rational_integral_bounds(&p, &vec![q(-2)], 0).is_err());
    }

    #[test]
    fn rational_integral_contains_independent_exact_value() {
        // Integral of (1+t)^-2 from zero to one is exactly one half.
        let numerator = vec![Q::one()];
        let denominator = vec![Q::one(), Q::from_integer(2.into()), Q::one()];
        let (lower, upper) = rational_integral_bounds(&numerator, &denominator, 5).unwrap();
        let half = Q::new(1.into(), 2.into());
        assert!(lower < half && upper > half);
        assert!(upper - lower < Q::new(1.into(), 20.into()));
        let negative = vec![-Q::one()];
        let (a, b) = rational_integral_bounds(&negative, &denominator, 5).unwrap();
        assert!(a < -half.clone() && b > -half);
    }

    #[test]
    fn denominator_crossing_zero_cannot_receive_an_integral_certificate() {
        assert!(rational_integral_bounds(
            &vec![Q::one()],
            &vec![Q::one(), Q::from_integer((-2).into())],
            4
        )
        .is_err());
    }
}
