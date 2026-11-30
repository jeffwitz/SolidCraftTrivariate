//! Exact rational operations on homogeneous Bezier control polygons.
//!
//! Controls are homogeneous vectors over `BigRational`; every operation is an
//! identity on the represented polynomial map (no fitting, no rounding).
//! Subdivision and restriction preserve the homogeneous scale, so the end
//! control of a restricted span equals the exact homogeneous value of the
//! parent at that parameter. This lets callers share one canonical
//! homogeneous point between neighbouring spans.

use num_rational::BigRational;
use num_traits::{One, Zero};

pub type Q = BigRational;

/// Split a homogeneous Bezier polygon at `t`, returning `(left, right)`.
/// `left` represents `[0, t]` and `right` represents `[t, 1]`, both
/// reparameterized affinely onto `[0, 1]`.
pub fn split<const N: usize>(controls: &[[Q; N]], t: &Q) -> (Vec<[Q; N]>, Vec<[Q; N]>) {
    let n = controls.len();
    let mut work = controls.to_vec();
    let mut left = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    let s = Q::one() - t;
    left.push(work[0].clone());
    right.push(work[n - 1].clone());
    for level in 1..n {
        for i in 0..n - level {
            work[i] = std::array::from_fn(|k| &work[i][k] * &s + &work[i + 1][k] * t);
        }
        left.push(work[0].clone());
        right.push(work[n - 1 - level].clone());
    }
    right.reverse();
    (left, right)
}

/// Homogeneous value at `t` (de Casteljau).
pub fn evaluate<const N: usize>(controls: &[[Q; N]], t: &Q) -> [Q; N] {
    let (left, _) = split(controls, t);
    left.last().cloned().expect("nonempty control polygon")
}

/// Exact restriction to `[a, b]` with `0 <= a < b <= 1`, reparameterized onto
/// `[0, 1]`. End controls equal the parent's homogeneous values at `a`, `b`.
pub fn restrict<const N: usize>(
    controls: &[[Q; N]],
    a: &Q,
    b: &Q,
) -> Result<Vec<[Q; N]>, &'static str> {
    if controls.is_empty() || a < &Q::zero() || b > &Q::one() || a >= b {
        return Err("invalid Bezier restriction interval");
    }
    let upper = if b == &Q::one() {
        controls.to_vec()
    } else {
        split(controls, b).0
    };
    if a.is_zero() {
        return Ok(upper);
    }
    let local = a / b;
    Ok(split(&upper, &local).1)
}

/// Exact degree elevation to `target >= degree`.
pub fn elevate<const N: usize>(
    controls: &[[Q; N]],
    target: usize,
) -> Result<Vec<[Q; N]>, &'static str> {
    if controls.is_empty() || target + 1 < controls.len() {
        return Err("invalid Bezier degree elevation");
    }
    let mut current = controls.to_vec();
    while current.len() < target + 1 {
        let n = current.len(); // new degree is n
        let degree = Q::from_integer(n.into());
        let mut next = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let alpha = Q::from_integer(i.into()) / &degree;
            let beta = Q::one() - &alpha;
            next.push(std::array::from_fn(|k| {
                let mut value = Q::zero();
                if i > 0 {
                    value += &current[i - 1][k] * &alpha;
                }
                if i < n {
                    value += &current[i][k] * &beta;
                }
                value
            }));
        }
        current = next;
    }
    Ok(current)
}

/// Multiply a homogeneous polygon by the positive linear polynomial
/// `alpha (1-t) + beta t`. The represented rational map is unchanged; the
/// degree rises by one and the end homogeneous values scale by `alpha`, `beta`.
pub fn multiply_linear<const N: usize>(
    controls: &[[Q; N]],
    alpha: &Q,
    beta: &Q,
) -> Result<Vec<[Q; N]>, &'static str> {
    if controls.is_empty() || alpha <= &Q::zero() || beta <= &Q::zero() {
        return Err("invalid positive linear gauge factor");
    }
    let n = controls.len(); // new degree is n
    let degree = Q::from_integer(n.into());
    Ok((0..=n)
        .map(|i| {
            let index = Q::from_integer(i.into());
            std::array::from_fn(|k| {
                let mut value = Q::zero();
                if i < n {
                    value += &controls[i][k] * alpha * (&degree - &index) / &degree;
                }
                if i > 0 {
                    value += &controls[i - 1][k] * beta * &index / &degree;
                }
                value
            })
        })
        .collect())
}

/// Whether two homogeneous vectors are equal up to a positive scale.
pub fn projectively_equal<const N: usize>(a: &[Q; N], b: &[Q; N]) -> bool {
    let w = N - 1;
    if a[w] <= Q::zero() || b[w] <= Q::zero() {
        return false;
    }
    (0..N).all(|k| &a[k] * &b[w] == &b[k] * &a[w])
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigInt;

    fn q(n: i64, d: i64) -> Q {
        Q::new(BigInt::from(n), BigInt::from(d))
    }
    fn circle() -> Vec<[Q; 3]> {
        // ((1-t^2)/(1+t^2), 2t/(1+t^2)) on [0, 1].
        vec![
            [q(1, 1), q(0, 1), q(1, 1)],
            [q(1, 1), q(1, 1), q(1, 1)],
            [q(0, 1), q(2, 1), q(2, 1)],
        ]
    }

    #[test]
    fn restriction_endpoints_equal_parent_homogeneous_values() {
        let c = circle();
        let (a, b) = (q(1, 3), q(3, 4));
        let r = restrict(&c, &a, &b).unwrap();
        assert_eq!(r[0], evaluate(&c, &a));
        assert_eq!(r[2], evaluate(&c, &b));
        // Interior agreement at the restricted midpoint.
        let mid = evaluate(&r, &q(1, 2));
        let parent = evaluate(&c, &(&a + (&b - &a) * q(1, 2)));
        assert_eq!(mid, parent);
    }

    #[test]
    fn elevation_and_linear_gauge_preserve_the_rational_map() {
        let c = circle();
        let e = elevate(&c, 4).unwrap();
        let g = multiply_linear(&c, &q(2, 1), &q(5, 3)).unwrap();
        for t in [q(0, 1), q(1, 5), q(2, 3), q(1, 1)] {
            let base = evaluate(&c, &t);
            assert!(projectively_equal(&base, &evaluate(&e, &t)));
            assert!(projectively_equal(&base, &evaluate(&g, &t)));
        }
        assert_eq!(g[0][2], q(2, 1));
        assert_eq!(g[3][2], &c[2][2] * q(5, 3));
    }
}
