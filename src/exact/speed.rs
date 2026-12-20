//! Certified speed of a planar rational Bézier curve on its closed unit interval.
use super::{
    bezier::{self, Q},
    polynomial as p,
};
use num_traits::{One, Zero};

pub(crate) type Net = Vec<[Q; 3]>;

/// The positive Möbius map lambda*s/(1-s+lambda*s) multiplies the i-th
/// homogeneous coefficient by lambda^i. No point of the locus is refitted.
pub(crate) fn change_clock(net: &[[Q; 3]], lambda: &Q) -> Net {
    let mut factor = Q::one();
    net.iter()
        .map(|h| {
            let point = std::array::from_fn(|k| &h[k] * &factor);
            factor *= lambda;
            point
        })
        .collect()
}

/// Coefficients of |X'W-XW'|² and W⁴ at a common degree. The denominator
/// coefficients are positive by the Bernstein product formula.
fn quotient(net: &[[Q; 3]]) -> Result<Vec<[Q; 2]>, &'static str> {
    let degree = 4 * (net.len() - 1);
    let power =
        |k: usize| p::bernstein_to_power(&net.iter().map(|h| h[k].clone()).collect::<Vec<_>>());
    let w = power(2);
    let dw = p::derivative(&w);
    let ww = p::mul(&w, &w);
    let mut n = vec![Q::zero()];
    for k in 0..2 {
        let x = power(k);
        let u = p::sub(&p::mul(&p::derivative(&x), &w), &p::mul(&x, &dw));
        n = p::add(&n, &p::mul(&u, &u));
    }
    let num = p::power_to_bernstein(&n, degree)?;
    let den = p::power_to_bernstein(&p::mul(&ww, &ww), degree)?;
    Ok(num.into_iter().zip(den).map(|(a, b)| [a, b]).collect())
}

fn bounds(coef: &[[Q; 2]], ratio2: &Q, depth: usize) -> Option<[Q; 2]> {
    let ratios = coef.iter().map(|[a, b]| a / b);
    let low = ratios.clone().min()?;
    let high = ratios.max()?;
    if low > Q::zero() && high <= &low * ratio2 {
        return Some([low, high]);
    }
    if depth == 0 {
        return None;
    }
    let (a, b) = bezier::split(coef, &Q::new(1.into(), 2.into()));
    let [al, ah] = bounds(&a, ratio2, depth - 1)?;
    let [bl, bh] = bounds(&b, ratio2, depth - 1)?;
    let (lo, hi) = (al.min(bl), ah.max(bh));
    (hi <= &lo * ratio2).then_some([lo, hi])
}

/// Try identity first. Equalizing endpoint speeds suggests a fourth root
/// of the squared-speed ratio. Rounding only proposes a candidate; acceptance
/// depends exclusively on the exact new Bernstein enclosure.
pub(crate) fn clock(net: &[[Q; 3]], ratio2: &Q) -> Result<Option<(Q, [Q; 2])>, &'static str> {
    let coef = quotient(net)?;
    let a = &coef[0][0] / &coef[0][1];
    let last = &coef[coef.len() - 1];
    let b = &last[0] / &last[1];
    if a.is_zero() || b.is_zero() {
        return Err("stationary rail endpoint");
    }
    if let Some(range) = bounds(&coef, ratio2, 3) {
        return Ok(Some((Q::one(), range)));
    }
    let q = if a > b { &a / &b } else { &b / &a };
    let mut lambda = p::sqrt_enclosure(&p::sqrt_enclosure(&q, 12)?.1, 6)?.1;
    if lambda.is_one() {
        return Ok(None);
    }
    if a > b {
        lambda = lambda.recip();
    }
    let new = change_clock(net, &lambda);
    Ok(bounds(&quotient(&new)?, ratio2, 3).map(|r| (lambda, r)))
}

/// Assign rational durations relative to the smallest upper speed. A common
/// spatial scale cancels *before* rounding. Check the combined clock exactly.
pub(crate) fn durations(ranges: &[[Q; 2]], ratio2: &Q) -> Result<(Vec<Q>, [Q; 2]), &'static str> {
    let reference = ranges.iter().map(|r| &r[1]).min().ok_or("empty rail")?;
    let mut time = ranges
        .iter()
        .map(|r| p::sqrt_enclosure(&(&r[1] / reference), 16).map(|b| b.1))
        .collect::<Result<Vec<_>, _>>()?;
    let sum: Q = time.iter().sum();
    for t in &mut time {
        *t /= &sum;
    }
    let scaled = |k: usize| ranges.iter().zip(&time).map(move |(r, t)| &r[k] / (t * t));
    let lo = scaled(0).min().ok_or("empty clock")?;
    let hi = scaled(1).max().ok_or("empty clock")?;
    if hi > &lo * ratio2 {
        return Err("whole rail speed not certified");
    }
    Ok((time, [lo, hi]))
}
