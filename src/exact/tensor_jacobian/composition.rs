//! Coefficientwise enclosures for a plane rational curve after a polynomial
//! change of parameter. Reuse the integer Bernstein product. No division or
//! reduction is needed between de Casteljau stages.
use super::{
    accumulate_product, binomial, BigInt, BigRational as Q, Integer, IntegerTerms, One,
    TensorBernstein, Zero,
};
use num_traits::Signed;
use std::array::from_fn;

type Result<T> = std::result::Result<T, &'static str>;

// Each stored term already includes its Bernstein binomial. Omit only the
// positive common scale, shared by X, Y and W (including at the endpoints).
fn terms(v: Vec<BigInt>) -> IntegerTerms {
    v.into_iter()
        .enumerate()
        .filter(|(_, c)| !c.is_zero())
        .map(|(i, c)| ([i, 0, 0], c))
        .collect()
}

fn unit(degree: usize) -> IntegerTerms {
    (0..=degree)
        .map(|i| ([i, 0, 0], binomial(degree, i)))
        .collect()
}

fn product(a: &IntegerTerms, b: &IntegerTerms, degree: usize) -> Vec<BigInt> {
    let mut out = vec![BigInt::zero(); degree + 1];
    accumulate_product(&mut out, [degree, 0, 0], a, b, true);
    out
}

fn substitute(p: &[[Q; 3]], t: &[Q]) -> Result<[IntegerTerms; 3]> {
    let m = t.len() - 1;
    let (right, d) = TensorBernstein::new([m, 0, 0], t.to_vec())?.integer_product_terms();
    let mut complement = unit(m).into_iter().map(|(_, b)| b * &d).collect::<Vec<_>>();
    for (idx, c) in &right {
        complement[idx[0]] -= c;
    }
    let left = terms(complement);
    let g = p
        .iter()
        .flatten()
        .fold(BigInt::one(), |s, c| s.lcm(c.denom()));
    let mut row: Vec<[IntegerTerms; 3]> = p
        .iter()
        .map(|q| {
            q.each_ref()
                .map(|c| vec![([0; 3], c.numer() * (&g / c.denom()))])
        })
        .collect();

    // A + (B-A)t, applied to all three homogeneous components. For the
    // rth stage the implicit denominator is g*d^r and the degree is m*r.
    for r in 1..p.len() {
        let degree = m * r;
        for i in 0..p.len() - r {
            row[i] = from_fn(|k| {
                let mut out = product(&row[i][k], &left, degree);
                accumulate_product(&mut out, [degree, 0, 0], &row[i + 1][k], &right, true);
                terms(out)
            });
        }
    }
    Ok(row.swap_remove(0))
}

/// Enclose both coordinate differences on the entire parameter span.
/// Check |X(t) - x W(t)| <= bound W(t) in the original comparison degree.
/// The caller separately verifies the endpoints and traversal of t.
pub(crate) fn within(p: &[[Q; 3]], t: &[Q], xy: [&[Q]; 2], bound: &Q) -> Result<bool> {
    if p.len() < 2 || t.len() < 2 || xy.iter().any(|a| a.len() != t.len()) || bound.is_negative() {
        return Err("invalid parameter graph enclosure");
    }
    let m = t.len() - 1;
    // Composition gives degree mn. Only a non-unit denominator needs
    // the extra factor of degree m. Raising the comparison degree in
    // the polynomial case would change the acceptance test.
    let polynomial = p.iter().all(|q| q[2].is_one());
    let extra = if polynomial { 0 } else { m };
    let order = (p.len() - 1)
        .checked_mul(m)
        .and_then(|d| d.checked_add(extra))
        .filter(|&d| d < usize::MAX)
        .ok_or("parameter graph degree overflow")?;
    let [x, y, w] = substitute(p, t)?;
    let ones = unit(extra);
    let weight = product(&w, &ones, order);
    if weight.iter().any(|c| !c.is_positive()) {
        return Ok(false);
    }
    let clock_weight = if polynomial {
        unit(order - m)
            .into_iter()
            .map(|(i, c)| (i, c * &weight[0]))
            .collect()
    } else {
        w
    };
    for (num, candidate) in [x, y].into_iter().zip(xy) {
        let (c, den) = TensorBernstein::new([m, 0, 0], candidate.to_vec())?.integer_product_terms();
        let limit = bound.numer() * &den;
        let target = product(&c, &clock_weight, order);
        for ((a, b), z) in product(&num, &ones, order)
            .into_iter()
            .zip(target)
            .zip(&weight)
        {
            if (a * &den - b).abs() * bound.denom() > z * &limit {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::polynomial::{
        add, bernstein_to_power as power, mul, power_to_bernstein as bern, sub,
    };

    // Independent Horner composition in the monomial basis. Return the
    // tightest of the coefficientwise bounds before any subdivision.
    fn oracle(p: &[[Q; 3]], t: &[Q], xy: [&[Q]; 2]) -> Q {
        let time = power(t);
        let compose = |k: usize| {
            let coords = p.iter().map(|q| q[k].clone()).collect::<Vec<_>>();
            power(&coords)
                .into_iter()
                .rev()
                .fold(vec![Q::zero()], |f, v| add(&mul(&f, &time), &vec![v]))
        };
        let w = compose(2);
        let unit = p.iter().all(|q| q[2].is_one());
        let degree = (t.len() - 1) * (p.len() - usize::from(unit));
        let weights = bern(&w, degree).unwrap();
        let mut worst = Q::zero();
        for (k, v) in xy.iter().enumerate() {
            let diff = sub(&compose(k), &mul(&power(v), &w));
            for (r, den) in bern(&diff, degree).unwrap().iter().zip(&weights) {
                worst = worst.max(r.abs() / den);
            }
        }
        worst
    }

    #[test]
    fn exact_graph_bound_keeps_the_same_decision_at_the_last_rational_bit() {
        let mut seed = 0x5ca1ed_u64;
        let mut val = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            Q::new(((seed >> 56) as i32 - 128).into(), (seed % 23 + 1).into())
        };
        for i in 0..50 {
            let p = (0..i % 5 + 2)
                .map(|_| {
                    [
                        val(),
                        val(),
                        if i % 2 == 0 {
                            Q::one()
                        } else {
                            val().abs() + Q::one()
                        },
                    ]
                })
                .collect::<Vec<_>>();
            let mut t = [
                Q::zero(),
                Q::new(1.into(), 7.into()),
                Q::new(5.into(), 9.into()),
                Q::one(),
            ];
            if i % 3 == 0 {
                t.reverse();
            }
            let xy: [[Q; 4]; 2] = from_fn(|_| from_fn(|_| val()));
            let rows = xy.each_ref().map(|v| v.as_slice());
            let exact = oracle(&p, &t, rows);
            assert!(exact.is_positive() && within(&p, &t, rows, &exact).unwrap());
            let below = &exact - Q::new(BigInt::one(), exact.denom() << 130usize);
            assert!(!within(&p, &t, rows, &below).unwrap());
        }
    }

    #[test]
    fn identity_and_weight_sign_are_checked_before_admission() {
        let o = Q::one();
        let z = Q::zero();
        let mut p = [
            [z.clone(), o.clone(), o.clone()],
            [o.clone(), z.clone(), o.clone()],
        ];
        let x = [z.clone(), o.clone()];
        let y = [o.clone(), z.clone()];
        assert!(within(&p, &x, [&x, &y], &z).unwrap());
        let reverse = [o.clone(), z.clone()];
        assert!(within(&p, &reverse, [&y, &x], &z).unwrap());
        p[1][2] = z.clone();
        assert!(!within(&p, &x, [&x, &y], &Q::one()).unwrap());
        assert!(within(&p, &[], [&x, &y], &z).is_err());
    }
}
