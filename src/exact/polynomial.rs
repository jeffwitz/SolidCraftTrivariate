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

pub(crate) fn cross3(a: &[Polynomial; 3], b: &[Polynomial; 3]) -> [Polynomial; 3] {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        sub(&mul(&a[j], &b[k]), &mul(&a[k], &b[j]))
    })
}

pub(crate) fn dot3(a: &[Polynomial; 3], b: &[Polynomial; 3]) -> Polynomial {
    (0..3).fold(vec![BigRational::zero()], |x, i| {
        add(&x, &mul(&a[i], &b[i]))
    })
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

/// Divide a tensor-product Bernstein polynomial by its exact lower or upper
/// boundary parameter factor. The selected boundary coefficient plane must
/// vanish coefficientwise. Controls are flattened with the last axis varying
/// fastest, matching the trivariate block convention.
pub(crate) fn divide_tensor_bernstein_boundary(
    degrees: [usize; 3],
    controls: &[BigRational],
    axis: usize,
    upper: bool,
) -> Result<([usize; 3], Vec<BigRational>), &'static str> {
    let count = degrees
        .iter()
        .try_fold(1usize, |n, degree| n.checked_mul(degree + 1))
        .ok_or("tensor Bernstein size overflow")?;
    if axis >= 3 || controls.len() != count || degrees[axis] == 0 {
        return Err("invalid tensor Bernstein boundary division input");
    }
    let flat = |p: [usize; 3], d: [usize; 3]| (p[0] * (d[1] + 1) + p[1]) * (d[2] + 1) + p[2];
    let degree = degrees[axis];
    let boundary = if upper { degree } else { 0 };
    for i in 0..=degrees[0] {
        for j in 0..=degrees[1] {
            for k in 0..=degrees[2] {
                let p = [i, j, k];
                if p[axis] == boundary && !controls[flat(p, degrees)].is_zero() {
                    return Err("tensor Bernstein boundary plane is not exactly zero");
                }
            }
        }
    }

    let (quotient_degrees, terms) = tensor_boundary_division_terms(degrees, axis, upper)?;
    let quotient_count = quotient_degrees
        .iter()
        .try_fold(1usize, |n, degree| n.checked_mul(degree + 1))
        .ok_or("tensor Bernstein quotient size overflow")?;
    let mut quotient = vec![BigRational::zero(); quotient_count];
    for (target, source, numerator, denominator) in terms {
        quotient[target] =
            &controls[source] * BigRational::new(numerator.into(), denominator.into());
    }
    Ok((quotient_degrees, quotient))
}

/// Return flattened coefficient indices and rational scale factors for exact
/// division by `t` or `1-t` along one tensor axis.
pub(crate) fn tensor_boundary_division_terms(
    degrees: [usize; 3],
    axis: usize,
    upper: bool,
) -> Result<([usize; 3], Vec<(usize, usize, usize, usize)>), &'static str> {
    if axis >= 3 || degrees[axis] == 0 {
        return Err("invalid tensor Bernstein boundary division axis");
    }
    let mut quotient_degrees = degrees;
    quotient_degrees[axis] -= 1;
    let flat = |p: [usize; 3], d: [usize; 3]| (p[0] * (d[1] + 1) + p[1]) * (d[2] + 1) + p[2];
    let mut terms = Vec::new();
    for i in 0..=quotient_degrees[0] {
        for j in 0..=quotient_degrees[1] {
            for k in 0..=quotient_degrees[2] {
                let target = [i, j, k];
                let q_index = target[axis];
                let (source_index, numerator, denominator) = if upper {
                    (q_index, degrees[axis], degrees[axis] - q_index)
                } else {
                    (q_index + 1, degrees[axis], q_index + 1)
                };
                let mut source = target;
                source[axis] = source_index;
                terms.push((
                    flat(target, quotient_degrees),
                    flat(source, degrees),
                    numerator,
                    denominator,
                ));
            }
        }
    }
    Ok((quotient_degrees, terms))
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

pub(crate) fn binomial(n: usize, k: usize) -> BigInt {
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

/// Disjointness and clipping are the caller's responsibility. Only used
/// after rational_contacts has ruled out rational and repeated roots.
pub(crate) fn irrational_intervals(
    data: &[BigRational],
    bits: usize,
) -> Result<[[BigRational; 2]; 2], &'static str> {
    let power = bernstein_to_power(data);
    let [a, b, c] = power.as_slice() else {
        return Err("expected quadratic contact");
    };
    let d = b * b - a * c * BigInt::from(4);
    let (lo, hi) = sqrt_enclosure(&d, bits)?;
    let den = c * BigInt::from(2);
    Ok([[-&hi, -&lo], [lo, hi]].map(|r| {
        let mut pair = r.map(|v| (v - b) / &den);
        pair.sort();
        pair
    }))
}

/// Least denominator in a closed nonnegative rational interval, by
/// stripping common continued fraction terms.
pub(crate) fn simplest_between(
    mut a: BigRational,
    mut b: BigRational,
) -> Result<BigRational, &'static str> {
    if a.is_negative() || a > b {
        return Err("invalid rational interval");
    }
    let mut prefix = vec![];
    while a.ceil() > b {
        let n = a.floor();
        (a, b) = ((b - &n).recip(), (a - &n).recip());
        prefix.push(n);
    }
    Ok(prefix
        .into_iter()
        .rev()
        .fold(a.ceil(), |x, n| n + x.recip()))
}

/// Rational intersections including a repeated quadratic root counted once.
pub(crate) fn rational_contacts(bernstein: &[BigRational]) -> Option<Vec<BigRational>> {
    if let [a, b, c] = bernstein_to_power(bernstein).as_slice() {
        if b * b == a * c * BigInt::from(4) {
            return Some(vec![-b / (c * BigInt::from(2))]);
        }
    }
    rational_crossings(bernstein)
}

/// Only simple rational roots certify transverse splitting.
pub(crate) fn rational_crossings(bernstein: &[BigRational]) -> Option<Vec<BigRational>> {
    match bernstein_to_power(bernstein).as_slice() {
        [a] if !a.is_zero() => Some(vec![]),
        [a, b] => Some(vec![-a / b]),
        [a, b, c] => {
            let d = b * b - a * c * BigInt::from(4);
            if d.is_negative() {
                return Some(vec![]);
            }
            let r = rational_sqrt(&d)?;
            let den = c * BigInt::from(2);
            Some(vec![(-b - &r) / &den, (-b + r) / den])
        }
        _ => None,
    }
}

pub(crate) fn rational_sqrt(value: &BigRational) -> Option<BigRational> {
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
    // Start with the lowest degree: a nonzero constant already proves
    // coprimality. This is common for uniformly weighted geometric charts.
    let (first, seed) = polynomials
        .iter()
        .enumerate()
        .filter(|(_, p)| !is_zero(p))
        .min_by_key(|(_, p)| p.iter().rposition(|v| !v.is_zero()))
        .ok_or("zero polynomial family")?;
    let mut gcd = monic(seed.clone());
    if gcd.len() == 1 {
        return Ok(gcd);
    }
    for (i, polynomial) in polynomials.iter().enumerate() {
        if i == first || is_zero(polynomial) {
            continue;
        }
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

/// One sign-changing root on (0,1), unique by the caller's variation test.
/// A Farey bracket excludes *all* rational roots once its next denominator
/// exceeds the primitive leading coefficient. Only then allow a proxy.
/// Return its exact parameter error bound, not a physical tolerance.
pub(crate) fn crossing_parameter(
    controls: &[BigRational],
    budget: usize,
) -> Result<(BigRational, BigRational), &'static str> {
    use num_integer::Integer;
    if controls.len() < 2 || &controls[0] * controls.last().unwrap() >= BigRational::zero() {
        return Err("unbracketed crossing");
    }
    let power = bernstein_to_power(controls);
    let common = power.iter().fold(BigInt::one(), |a, b| a.lcm(b.denom()));
    let z: Vec<_> = power
        .iter()
        .map(|b| b.numer() * (&common / b.denom()))
        .collect();
    let content = z.iter().fold(BigInt::zero(), |a, b| a.gcd(b));
    let lead = z.last().unwrap().abs() / content;
    let budget = BigInt::from(budget);
    let mut lo = BigRational::zero();
    let mut hi = BigRational::one();
    let mut candidates = None;
    for _ in 0..1024 {
        let d = lo.denom() + hi.denom();
        if d > budget && candidates.is_none() {
            candidates = Some([lo.clone(), hi.clone()]);
        }
        if d > budget && d > lead {
            // Tighten the enclosure for comparison and for the physical proof.
            for _ in 0..32 {
                let m = (&lo + &hi) / BigInt::from(2);
                if evaluate(&power, &m).is_positive() == controls[0].is_positive() {
                    lo = m
                } else {
                    hi = m
                }
            }
            return candidates
                .unwrap()
                .into_iter()
                .filter(|u| !u.is_zero() && !u.is_one())
                .map(|u| {
                    let err = (&u - &lo).abs().max((&hi - &u).abs());
                    (u, err)
                })
                .min_by_key(|(_, err)| err.clone())
                .ok_or("no interior crossing parameter");
        }
        let u = BigRational::new(lo.numer() + hi.numer(), d);
        let y = evaluate(&power, &u);
        if y.is_zero() {
            return Ok((u, BigRational::zero()));
        }
        if y.is_positive() == controls[0].is_positive() {
            lo = u
        } else {
            hi = u
        }
    }
    Err("crossing isolation budget")
}

#[cfg(test)]
mod crossing_tests {
    use super::*;

    #[test]
    fn rational_root_survives_proxy_budget_and_degree_elevation() {
        // 37u-13 in quadratic Bernstein form, with a non-unit gauge.
        let b = [-26, 11, 48].map(|n| BigRational::new(n.into(), 7.into()));
        let (t, error) = crossing_parameter(&b, 8).unwrap();
        assert_eq!(t, BigRational::new(13.into(), 37.into()));
        assert!(error.is_zero());
    }

    #[test]
    fn irrational_root_is_enclosed_in_either_orientation() {
        for sign in [-1, 1] {
            let b = [-sign, -sign, sign].map(|n| BigRational::from_integer(n.into()));
            let (t, error) = crossing_parameter(&b, 128).unwrap();
            assert!(error.is_positive() && t.denom() <= &BigInt::from(128));
            let half = BigRational::new(1.into(), 2.into());
            assert!((&t - &error).pow(2) < half && (t + error).pow(2) > half);
        }
    }
}

#[cfg(test)]
mod boundary_division_tests {
    use super::*;

    fn flat([i, j, k]: [usize; 3], d: [usize; 3]) -> usize {
        (i * (d[1] + 1) + j) * (d[2] + 1) + k
    }

    #[test]
    fn tensor_boundary_division_by_lower_and_upper_parameters_is_exact() {
        let q_degrees = [1, 1, 1];
        let q: Vec<_> = (0..8)
            .map(|value| BigRational::new(value.into(), 3.into()))
            .collect();

        // N = u*q, whose u=0 Bernstein plane is exactly zero.
        let n_degrees = [2, 1, 1];
        let mut n = vec![BigRational::zero(); 12];
        for i in 0..=1 {
            for j in 0..=1 {
                for k in 0..=1 {
                    n[flat([i + 1, j, k], n_degrees)] =
                        &q[flat([i, j, k], q_degrees)] * BigRational::new((i + 1).into(), 2.into());
                }
            }
        }
        let (recovered_degrees, recovered) =
            divide_tensor_bernstein_boundary(n_degrees, &n, 0, false).unwrap();
        assert_eq!(recovered_degrees, q_degrees);
        assert_eq!(recovered, q);

        // N = (1-v)*q, with q's v degree elevated to one before multiplying.
        let q_degrees = [1, 1, 1];
        let q: Vec<_> = (0..8)
            .map(|value| BigRational::new((value + 1).into(), 5.into()))
            .collect();
        let n_degrees = [1, 2, 1];
        let mut n = vec![BigRational::zero(); 12];
        for i in 0..=1 {
            for j in 0..=1 {
                for k in 0..=1 {
                    n[flat([i, j, k], n_degrees)] =
                        &q[flat([i, j, k], q_degrees)] * BigRational::new((2 - j).into(), 2.into());
                }
            }
        }
        let (recovered_degrees, recovered) =
            divide_tensor_bernstein_boundary(n_degrees, &n, 1, true).unwrap();
        assert_eq!(recovered_degrees, q_degrees);
        assert_eq!(recovered, q);
    }

    #[test]
    fn tensor_boundary_division_refuses_a_nonzero_boundary_plane() {
        let values = vec![BigRational::one(); 8];
        assert!(divide_tensor_bernstein_boundary([1, 1, 1], &values, 0, false).is_err());
    }
}

/// Compose a tensor Bézier net with two power polynomials. Both input
/// coordinates use the same local parameter. Keep one homogeneous gauge.
pub(crate) fn patch_trace<const N: usize>(
    net: &[[BigRational; N]],
    shape: [usize; 2],
    uv: [&Polynomial; 2],
) -> Result<[Polynomial; N], &'static str> {
    if shape.contains(&0) || shape[0].checked_mul(shape[1]) != Some(net.len()) {
        return Err("invalid trace net");
    }
    fn reduce(mut row: Vec<Polynomial>, x: &Polynomial) -> Polynomial {
        while row.len() > 1 {
            row = row
                .windows(2)
                .map(|p| add(&p[0], &mul(x, &sub(&p[1], &p[0]))))
                .collect();
        }
        row.pop().unwrap()
    }
    Ok(std::array::from_fn(|k| {
        let lines = net
            .chunks_exact(shape[1])
            .map(|line| reduce(line.iter().map(|p| vec![p[k].clone()]).collect(), uv[1]))
            .collect();
        reduce(lines, uv[0])
    }))
}
