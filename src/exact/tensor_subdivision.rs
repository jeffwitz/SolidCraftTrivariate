//! Exact midpoint restriction of a scalar tensor Bernstein polynomial.
use super::polynomial::split_bernstein_half;
use num_rational::BigRational;

pub(crate) fn split_axis_half(
    degrees: [usize; 3],
    coefficients: &[BigRational],
    axis: usize,
) -> Result<(Vec<BigRational>, Vec<BigRational>), &'static str> {
    if axis >= 3 {
        return Err("invalid Bernstein split axis");
    }
    let shape = degrees.map(|n| n.checked_add(1));
    let [Some(a), Some(b), Some(c)] = shape else {
        return Err("Bernstein shape overflow");
    };
    let shape = [a, b, c];
    if a.checked_mul(b).and_then(|n| n.checked_mul(c)) != Some(coefficients.len()) {
        return Err("invalid Bernstein coefficient count");
    }
    let stride: usize = shape[axis + 1..].iter().product();
    let width = shape[axis] * stride;
    let mut left = coefficients.to_vec();
    let mut right = left.clone();
    for start in (0..coefficients.len()).step_by(width) {
        for offset in 0..stride {
            let at = |i: usize| start + offset + i * stride;
            let row = (0..shape[axis])
                .map(|i| coefficients[at(i)].clone())
                .collect::<Vec<_>>();
            let (l, r) = split_bernstein_half(&row)?;
            for (i, (lo, hi)) in l.into_iter().zip(r).enumerate() {
                left[at(i)] = lo;
                right[at(i)] = hi;
            }
        }
    }
    Ok((left, right))
}
