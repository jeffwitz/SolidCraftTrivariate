//! Shared exact univariate polynomial operations over rational coefficients.

use num_bigint::{BigInt, BigUint};
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

/// Power-basis coefficients in ascending order.
pub(crate) type Polynomial = Vec<BigRational>;

pub(crate) fn trim(mut p: Polynomial) -> Polynomial {
    while p.len() > 1 && p.last().is_some_and(Zero::is_zero) {
        p.pop();
    }
    if p.is_empty() {
        p.push(BigRational::zero());
    }
    p
}

pub(crate) fn degree(p: &Polynomial) -> usize {
    trim(p.clone()).len().saturating_sub(1)
}

pub(crate) fn is_zero(p: &Polynomial) -> bool {
    p.iter().all(Zero::is_zero)
}

pub(crate) fn add(a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut out = vec![BigRational::zero(); a.len().max(b.len())];
    for (i, value) in a.iter().enumerate() {
        out[i] += value;
    }
    for (i, value) in b.iter().enumerate() {
        out[i] += value;
    }
    trim(out)
}

pub(crate) fn sub(a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut out = vec![BigRational::zero(); a.len().max(b.len())];
    for (i, value) in a.iter().enumerate() {
        out[i] += value;
    }
    for (i, value) in b.iter().enumerate() {
        out[i] -= value;
    }
    trim(out)
}

pub(crate) fn scale(a: &Polynomial, factor: &BigRational) -> Polynomial {
    trim(a.iter().map(|value| value * factor).collect())
}

pub(crate) fn mul(a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut out = vec![BigRational::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    trim(out)
}

pub(crate) fn derivative(a: &Polynomial) -> Polynomial {
    if a.len() < 2 {
        return vec![BigRational::zero()];
    }
    trim(
        a.iter()
            .enumerate()
            .skip(1)
            .map(|(i, value)| value * BigInt::from(i))
            .collect(),
    )
}

pub(crate) fn bernstein_to_power(controls: &[BigRational]) -> Polynomial {
    let n = controls.len().saturating_sub(1);
    let mut out = vec![BigRational::zero(); n + 1];
    for (i, value) in controls.iter().enumerate() {
        for (k, slot) in out.iter_mut().enumerate().skip(i) {
            let parity = if (k - i) % 2 == 0 {
                BigRational::one()
            } else {
                -BigRational::one()
            };
            *slot +=
                value * BigRational::from_integer(binomial(n, i) * binomial(n - i, k - i)) * parity;
        }
    }
    trim(out)
}

pub(crate) fn power_to_bernstein(
    power: &Polynomial,
    requested_degree: usize,
) -> Result<Vec<BigRational>, &'static str> {
    if requested_degree < degree(power) {
        return Err("power polynomial exceeds requested Bernstein degree");
    }
    let mut out = vec![BigRational::zero(); requested_degree + 1];
    for i in 0..=requested_degree {
        for (k, value) in power.iter().enumerate().take(i + 1) {
            out[i] += value * BigRational::new(binomial(i, k), binomial(requested_degree, k));
        }
    }
    Ok(out)
}

pub(crate) fn polynomial_bernstein_range(
    power: &Polynomial,
    degree: usize,
    start: &BigRational,
    end: &BigRational,
) -> Result<(BigRational, BigRational), &'static str> {
    let controls = power_to_bernstein(power, degree)?;
    let restricted = restrict_bernstein(&controls, start, end)?;
    let lower = restricted
        .iter()
        .min()
        .cloned()
        .ok_or("empty Bernstein span")?;
    let upper = restricted
        .iter()
        .max()
        .cloned()
        .ok_or("empty Bernstein span")?;
    Ok((lower, upper))
}

pub(crate) fn restrict_bernstein(
    controls: &[BigRational],
    start: &BigRational,
    end: &BigRational,
) -> Result<Vec<BigRational>, &'static str> {
    if controls.is_empty()
        || start < &BigRational::zero()
        || end > &BigRational::one()
        || start >= end
    {
        return Err("invalid Bernstein restriction interval");
    }
    let left = if end == &BigRational::one() {
        controls.to_vec()
    } else {
        split_bernstein(controls, end)?.0
    };
    if start.is_zero() {
        return Ok(left);
    }
    let relative = start / end;
    Ok(split_bernstein(&left, &relative)?.1)
}

pub(crate) fn split_bernstein(
    controls: &[BigRational],
    parameter: &BigRational,
) -> Result<(Vec<BigRational>, Vec<BigRational>), &'static str> {
    if controls.is_empty() || parameter < &BigRational::zero() || parameter > &BigRational::one() {
        return Err("invalid Bernstein split parameter");
    }
    let mut level = controls.to_vec();
    let mut left = vec![level[0].clone()];
    let mut right = vec![level[level.len() - 1].clone()];
    while level.len() > 1 {
        level = level
            .windows(2)
            .map(|pair| &pair[0] * (BigRational::one() - parameter) + &pair[1] * parameter)
            .collect();
        left.push(level[0].clone());
        right.push(level[level.len() - 1].clone());
    }
    right.reverse();
    Ok((left, right))
}

pub(crate) fn split_bernstein_half(
    controls: &[BigRational],
) -> Result<(Vec<BigRational>, Vec<BigRational>), &'static str> {
    split_bernstein(controls, &BigRational::new(BigInt::one(), BigInt::from(2)))
}

/// Enclose sqrt(value) in rationals with a binary grid. The returned bounds
/// are outward: lower^2 <= value <= upper^2.
pub(crate) fn sqrt_enclosure(
    value: &BigRational,
    bits: usize,
) -> Result<(BigRational, BigRational), &'static str> {
    if value < &BigRational::zero() {
        return Err("square root of negative rational");
    }
    if value.is_zero() {
        return Ok((BigRational::zero(), BigRational::zero()));
    }
    let numerator = value
        .numer()
        .to_biguint()
        .ok_or("negative square root numerator")?;
    let denominator = value
        .denom()
        .to_biguint()
        .ok_or("invalid square root denominator")?;
    let scale = BigUint::one() << bits;
    let scaled = (&numerator << (2 * bits)) / &denominator;
    let root = integer_sqrt(&scaled);
    let lower = BigRational::new(BigInt::from(root.clone()), BigInt::from(scale.clone()));
    if &lower * &lower == *value {
        Ok((lower.clone(), lower))
    } else {
        let upper = BigRational::new(BigInt::from(root + BigUint::one()), BigInt::from(scale));
        Ok((lower, upper))
    }
}

pub(crate) fn evaluate(power: &Polynomial, parameter: &BigRational) -> BigRational {
    power
        .iter()
        .rev()
        .fold(BigRational::zero(), |value, coefficient| {
            value * parameter + coefficient
        })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum StrictPositivityError {
    NonPositive,
    BudgetExceeded,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct StrictPositivityCertificate {
    pub leaves: usize,
    pub max_depth: usize,
}

/// Certify strict positivity from Bernstein convex hulls, subdividing exactly
/// at dyadic midpoints. Midpoint zeros/negative values disprove positivity;
/// an exhausted budget is indeterminate.
pub(crate) fn certify_strict_positive_bernstein(
    controls: &[BigRational],
    max_nodes: usize,
    max_depth: usize,
) -> Result<StrictPositivityCertificate, StrictPositivityError> {
    if controls.is_empty() || max_nodes == 0 {
        return Err(StrictPositivityError::BudgetExceeded);
    }
    let mut visited = 0;
    let mut certificate = StrictPositivityCertificate {
        leaves: 0,
        max_depth: 0,
    };
    certify_positive_recursive(
        controls,
        0,
        max_nodes,
        max_depth,
        &mut visited,
        &mut certificate,
    )?;
    Ok(certificate)
}

fn certify_positive_recursive(
    controls: &[BigRational],
    depth: usize,
    max_nodes: usize,
    max_depth: usize,
    visited: &mut usize,
    certificate: &mut StrictPositivityCertificate,
) -> Result<(), StrictPositivityError> {
    *visited += 1;
    if *visited > max_nodes {
        return Err(StrictPositivityError::BudgetExceeded);
    }
    if controls.iter().all(Signed::is_positive) {
        certificate.leaves += 1;
        certificate.max_depth = certificate.max_depth.max(depth);
        return Ok(());
    }
    if controls.first().is_none_or(|value| !value.is_positive())
        || controls.last().is_none_or(|value| !value.is_positive())
    {
        return Err(StrictPositivityError::NonPositive);
    }
    let half = BigRational::new(BigInt::one(), BigInt::from(2));
    let (left, right) =
        split_bernstein(controls, &half).map_err(|_| StrictPositivityError::BudgetExceeded)?;
    if left.last().is_none_or(|value| !value.is_positive()) {
        return Err(StrictPositivityError::NonPositive);
    }
    if depth >= max_depth {
        return Err(StrictPositivityError::BudgetExceeded);
    }
    certify_positive_recursive(&left, depth + 1, max_nodes, max_depth, visited, certificate)?;
    certify_positive_recursive(
        &right,
        depth + 1,
        max_nodes,
        max_depth,
        visited,
        certificate,
    )
}

fn binomial(n: usize, k: usize) -> BigInt {
    let k = k.min(n - k);
    let mut value = BigInt::one();
    for i in 0..k {
        value = value * BigInt::from(n - i) / BigInt::from(i + 1);
    }
    value
}

pub(crate) fn polynomial_square_root(p: &Polynomial) -> Option<Polynomial> {
    let p = trim(p.clone());
    if p[0] <= BigRational::zero() {
        return None;
    }
    let root0 = rational_sqrt(&p[0])?;
    let source_degree = degree(&p);
    if source_degree % 2 != 0 {
        return None;
    }
    let root_degree = source_degree / 2;
    let mut root = vec![BigRational::zero(); root_degree + 1];
    root[0] = root0;
    for k in 1..=root_degree {
        let mut remainder = p.get(k).cloned().unwrap_or_else(BigRational::zero);
        for i in 1..k {
            remainder -= &root[i] * &root[k - i];
        }
        root[k] = remainder / (&root[0] * BigInt::from(2));
    }
    (mul(&root, &root) == p).then(|| trim(root))
}

fn rational_sqrt(value: &BigRational) -> Option<BigRational> {
    if value <= &BigRational::zero() {
        return None;
    }
    let numerator = value.numer().to_biguint()?;
    let denominator = value.denom().to_biguint()?;
    let root_numerator = integer_sqrt(&numerator);
    let root_denominator = integer_sqrt(&denominator);
    if &root_numerator * &root_numerator != numerator
        || &root_denominator * &root_denominator != denominator
    {
        return None;
    }
    Some(BigRational::new(
        BigInt::from(root_numerator),
        BigInt::from(root_denominator),
    ))
}

fn integer_sqrt(n: &BigUint) -> BigUint {
    if n.is_zero() {
        return BigUint::zero();
    }
    let mut x = BigUint::one() << ((n.bits() as usize + 1) / 2);
    loop {
        let y = (&x + n / &x) >> 1usize;
        if y >= x {
            return x;
        }
        x = y;
    }
}

pub(crate) fn div_rem(
    a: &Polynomial,
    b: &Polynomial,
) -> Result<(Polynomial, Polynomial), &'static str> {
    let b = trim(b.clone());
    if is_zero(&b) {
        return Err("polynomial division by zero");
    }
    let mut remainder = trim(a.clone());
    let quotient_degree = degree(&remainder).saturating_sub(degree(&b));
    let mut quotient = vec![BigRational::zero(); quotient_degree + 1];
    while !is_zero(&remainder) && degree(&remainder) >= degree(&b) {
        let shift = degree(&remainder) - degree(&b);
        let coefficient = remainder.last().ok_or("missing polynomial lead")?
            / b.last().ok_or("missing divisor lead")?;
        quotient[shift] = coefficient.clone();
        let mut term = vec![BigRational::zero(); shift];
        term.extend(b.iter().map(|value| value * &coefficient));
        remainder = sub(&remainder, &term);
    }
    Ok((trim(quotient), trim(remainder)))
}

fn monic(p: Polynomial) -> Polynomial {
    let p = trim(p);
    if let Some(lead) = p.last() {
        if !lead.is_zero() {
            return scale(&p, &lead.recip());
        }
    }
    p
}

pub(crate) fn common_factor(polynomials: &[Polynomial]) -> Result<Polynomial, &'static str> {
    let mut gcd = polynomials
        .iter()
        .find(|p| !is_zero(p))
        .cloned()
        .ok_or("zero polynomial family")?;
    gcd = monic(gcd);
    for polynomial in polynomials.iter().filter(|p| !is_zero(p)) {
        let mut a = gcd;
        let mut b = monic(polynomial.clone());
        while !is_zero(&b) {
            let remainder = div_rem(&a, &b)?.1;
            a = b;
            b = monic(remainder);
        }
        gcd = monic(a);
        if degree(&gcd) == 0 {
            break;
        }
    }
    Ok(gcd)
}

pub(crate) fn exact_div(a: &Polynomial, b: &Polynomial) -> Option<Polynomial> {
    let (quotient, remainder) = div_rem(a, b).ok()?;
    is_zero(&remainder).then_some(quotient)
}
