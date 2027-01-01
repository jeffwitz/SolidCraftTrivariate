//! Exact rational operations on homogeneous Bezier control polygons.
//!
//! Controls are homogeneous vectors over `BigRational`; every operation is an
//! identity on the represented polynomial map (no fitting, no rounding).
//! Subdivision and restriction preserve the homogeneous scale, so the end
//! control of a restricted span equals the exact homogeneous value of the
//! parent at that parameter. This lets callers share one canonical
//! homogeneous point between neighbouring spans.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Zero};

pub type Q = BigRational;

/// Multiply a vector Bernstein curve by one scalar power polynomial.
/// Keep an explicit target degree across the components and neighboring spans.
pub(crate) fn multiply_polynomial<const N: usize>(
    line: &[[Q; N]],
    factor: &super::polynomial::Polynomial,
    degree: usize,
) -> Result<Vec<[Q; N]>, &'static str> {
    use super::polynomial::{bernstein_to_power, mul, power_to_bernstein};
    let mut out = vec![std::array::from_fn(|_| Q::zero()); degree + 1];
    for j in 0..N {
        let c = bernstein_to_power(&line.iter().map(|h| h[j].clone()).collect::<Vec<_>>());
        for (h, x) in out
            .iter_mut()
            .zip(power_to_bernstein(&mul(factor, &c), degree)?)
        {
            h[j] = x;
        }
    }
    Ok(out)
}

/// Split a homogeneous Bezier polygon at `t`, returning `(left, right)`.
/// `left` represents `[0, t]` and `right` represents `[t, 1]`, both
/// reparameterized affinely onto `[0, 1]`.
pub fn split<const N: usize>(controls: &[[Q; N]], t: &Q) -> (Vec<[Q; N]>, Vec<[Q; N]>) {
    let s = Q::one() - t;
    split_by(controls, |a, b| {
        std::array::from_fn(|k| &a[k] * &s + &b[k] * t)
    })
}

pub(super) fn split_by<T: Clone>(controls: &[T], mix: impl Fn(&T, &T) -> T) -> (Vec<T>, Vec<T>) {
    let n = controls.len();
    let mut work = controls.to_vec();
    let mut left = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    left.push(work[0].clone());
    right.push(work[n - 1].clone());
    for level in 1..n {
        for i in 0..n - level {
            work[i] = mix(&work[i], &work[i + 1]);
        }
        left.push(work[0].clone());
        right.push(work[n - 1 - level].clone());
    }
    right.reverse();
    (left, right)
}

/// Numerical dyadic restriction of a tensor field in homogeneous form.
/// This shares the tensor order and subdivision triangle used for exact
/// geometry. It does not provide an outward-rounded certificate.
pub fn bisect_tensor_f64<const N: usize>(
    degrees: [usize; 3],
    controls: &[[f64; N]],
    axis: usize,
) -> Result<(Vec<[f64; N]>, Vec<[f64; N]>), &'static str> {
    super::tensor_subdivision::split(degrees, controls, axis, |row| {
        Ok(split_by(row, |a, b| {
            std::array::from_fn(|i| a[i].midpoint(b[i]))
        }))
    })
}

/// Homogeneous value at `t` (de Casteljau).
pub fn evaluate<const N: usize>(controls: &[[Q; N]], t: &Q) -> [Q; N] {
    let (left, _) = split(controls, t);
    left.last().cloned().expect("nonempty control polygon")
}

/// Homogeneous tensor value and its three first parameter derivatives.
/// Storage is lexicographic with the third parameter varying fastest.
pub fn evaluate_tensor<const N: usize>(
    degrees: [usize; 3],
    controls: &[[Q; N]],
    parameter: &[Q; 3],
) -> Result<([Q; N], [[Q; N]; 3]), &'static str> {
    let count = (degrees[0] + 1)
        .checked_mul(degrees[1] + 1)
        .and_then(|v| v.checked_mul(degrees[2] + 1))
        .ok_or("tensor Bezier degree overflow")?;
    if controls.len() != count {
        return Err("invalid tensor Bezier control count");
    }
    let value = tensor_value(degrees, controls, parameter);
    let mut derivatives: [[Q; N]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| Q::zero()));
    for axis in 0..3 {
        if degrees[axis] == 0 {
            continue;
        }
        let mut d = degrees;
        d[axis] -= 1;
        let mut net = Vec::new();
        let stride = [(degrees[1] + 1) * (degrees[2] + 1), degrees[2] + 1, 1];
        let factor = Q::from_integer(degrees[axis].into());
        for i in 0..=d[0] {
            for j in 0..=d[1] {
                for k in 0..=d[2] {
                    let index = i * stride[0] + j * stride[1] + k;
                    net.push(std::array::from_fn(|component| {
                        (&controls[index + stride[axis]][component] - &controls[index][component])
                            * &factor
                    }));
                }
            }
        }
        derivatives[axis] = tensor_value(d, &net, parameter);
    }
    Ok((value, derivatives))
}

/// Integer homogeneous value of a tensor net at `parameter / denominator`, up
/// to one common positive factor. The same triangle as the rational value.
pub(crate) fn integer_tensor_value<const N: usize>(
    degrees: [usize; 3],
    controls: &[[BigInt; N]],
    parameter: [u32; 3],
    denominator: u32,
) -> [BigInt; N] {
    let mut values = controls.to_vec();
    for axis in (0..3).rev() {
        let t = parameter[axis];
        values = values
            .chunks_exact(degrees[axis] + 1)
            .map(|line| {
                let (left, _) = split_by(line, |a, b| {
                    std::array::from_fn(|i| &a[i] * (denominator - t) + &b[i] * t)
                });
                left[left.len() - 1].clone()
            })
            .collect();
    }
    values.swap_remove(0)
}

pub(crate) fn tensor_value<const N: usize>(
    degrees: [usize; 3],
    controls: &[[Q; N]],
    parameter: &[Q; 3],
) -> [Q; N] {
    let mut values = controls.to_vec();
    for axis in (0..3).rev() {
        values = values
            .chunks_exact(degrees[axis] + 1)
            .map(|line| evaluate(line, &parameter[axis]))
            .collect();
    }
    values[0].clone()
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

/// (i a + (n-i) b) / n. In particular, homogeneous lattice
/// coefficients have unit denominator. Reduce only once for each
/// resulting coefficient, with Euclidean reduction before a long gcd.
fn weighted(a: &Q, b: &Q, i: usize, n: usize) -> Q {
    use num_integer::Integer;
    if a == b || i == n {
        return a.clone();
    }
    if i == 0 {
        return b.clone();
    }
    let (p, q) = if a.denom() == b.denom() {
        (a.numer() * i + b.numer() * (n - i), a.denom() * n)
    } else {
        (
            a.numer() * b.denom() * i + b.numer() * a.denom() * (n - i),
            a.denom() * b.denom() * n,
        )
    };
    if p.is_zero() {
        return Q::zero();
    }
    if q.is_one() {
        return Q::from_integer(p);
    }
    let g = (&p % &q).gcd(&q);
    if g.is_one() {
        Q::new_raw(p, q)
    } else {
        Q::new_raw(p / &g, q / g)
    }
}

/// Exact degree elevation to `target >= degree`.
pub fn elevate<const N: usize>(
    controls: &[[Q; N]],
    target: usize,
) -> Result<Vec<[Q; N]>, &'static str> {
    if controls.is_empty() || target + 1 < controls.len() {
        return Err("invalid Bezier degree elevation");
    }
    if let [a, b] = controls {
        return Ok((0..=target)
            .map(|i| std::array::from_fn(|k| weighted(&b[k], &a[k], i, target)))
            .collect());
    }
    let mut current = controls.to_vec();
    while current.len() < target + 1 {
        let n = current.len();
        let mut next = Vec::with_capacity(n + 1);
        next.push(current[0].clone());
        for i in 1..n {
            next.push(std::array::from_fn(|k| {
                weighted(&current[i - 1][k], &current[i][k], i, n)
            }));
        }
        next.push(current[n - 1].clone());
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
    fn tensor_value_and_derivatives_follow_exact_mixed_polynomial() {
        // f(u,v,w)=u²+2uv+3w, represented exactly at degree (2,1,1).
        let mut controls = Vec::new();
        for i in 0..=2 {
            for j in 0..=1 {
                for k in 0..=1 {
                    controls.push([q(i64::from(i == 2), 1) + q(i * j, 1) + q(3 * k, 1)]);
                }
            }
        }
        let parameter = [q(1, 3), q(2, 5), q(3, 7)];
        let (value, derivative) = evaluate_tensor([2, 1, 1], &controls, &parameter).unwrap();
        let [u, v, w] = parameter;
        assert_eq!(value[0], &u * &u + q(2, 1) * &u * &v + q(3, 1) * &w);
        assert_eq!(derivative[0][0], q(2, 1) * (&u + &v));
        assert_eq!(derivative[1][0], q(2, 1) * &u);
        assert_eq!(derivative[2][0], q(3, 1));
        assert!(evaluate_tensor([2, 1, 1], &controls[..11], &[u, v, w]).is_err());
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

fn binomial(n: usize, k: usize) -> Q {
    let mut r = Q::one();
    for i in 0..k {
        r = r * Q::from_integer((n - i).into()) / Q::from_integer((i + 1).into());
    }
    r
}

/// Power-basis coefficients (constant first) of a Bernstein polynomial.
fn to_power(c: &[Q]) -> Vec<Q> {
    let n = c.len() - 1;
    (0..=n)
        .map(|k| {
            let mut a = Q::zero();
            for (i, ci) in c.iter().enumerate().take(k + 1) {
                let term = ci * binomial(n, k) * binomial(k, i);
                if (k - i) % 2 == 0 {
                    a += term;
                } else {
                    a -= term;
                }
            }
            a
        })
        .collect()
}

/// Bernstein coefficients of degree `n` of a power-basis polynomial.
fn to_bernstein(a: &[Q], n: usize) -> Vec<Q> {
    (0..=n)
        .map(|i| {
            let mut c = Q::zero();
            for (k, ak) in a.iter().enumerate().take(i + 1) {
                c += ak * binomial(i, k) / binomial(n, k);
            }
            c
        })
        .collect()
}

fn trim(mut p: Vec<Q>) -> Vec<Q> {
    while p.len() > 1 && p.last().is_some_and(Zero::is_zero) {
        p.pop();
    }
    p
}

/// Remainder and quotient of power-basis polynomials (`b` nonzero).
fn divide(a: &[Q], b: &[Q]) -> (Vec<Q>, Vec<Q>) {
    let b = trim(b.to_vec());
    let mut r = trim(a.to_vec());
    let db = b.len() - 1;
    let mut q = vec![Q::zero(); r.len().saturating_sub(db).max(1)];
    while r.len() > db && !(r.len() == 1 && r[0].is_zero()) {
        let k = r.len() - 1 - db;
        let f = r.last().unwrap() / b.last().unwrap();
        for (i, bi) in b.iter().enumerate() {
            r[k + i] -= &f * bi;
        }
        q[k] = f;
        r = trim(r);
        if r.len() - 1 < db || (r.len() == 1 && r[0].is_zero()) {
            break;
        }
    }
    (r, q)
}

fn gcd(a: &[Q], b: &[Q]) -> Vec<Q> {
    let (mut a, mut b) = (trim(a.to_vec()), trim(b.to_vec()));
    while !(b.len() == 1 && b[0].is_zero()) {
        let (r, _) = divide(&a, &b);
        a = b;
        b = r;
    }
    let lead = a.last().unwrap().clone();
    a.iter().map(|x| x / &lead).collect()
}

/// Remove the common polynomial factor of the homogeneous components of a
/// Bézier curve: the same rational curve with the same parameter, at the
/// lowest degree. The last component (weight) stays positive.
pub fn remove_common_factor<const N: usize>(controls: &[[Q; N]]) -> Vec<[Q; N]> {
    let n = controls.len() - 1;
    if n == 0 {
        return controls.to_vec();
    }
    let power: Vec<Vec<Q>> = (0..N)
        .map(|k| to_power(&controls.iter().map(|c| c[k].clone()).collect::<Vec<_>>()))
        .collect();
    let mut g = power[N - 1].clone();
    for p in &power[..N - 1] {
        if trim(p.clone()).iter().any(|x| !x.is_zero()) {
            g = gcd(&g, p);
        }
    }
    let g = trim(g);
    if g.len() <= 1 {
        return controls.to_vec();
    }
    let m = n - (g.len() - 1);
    let reduced: Vec<Vec<Q>> = power
        .iter()
        .map(|p| {
            let (r, q) = divide(p, &g);
            debug_assert!(r.iter().all(Zero::is_zero));
            let mut q = q;
            q.resize(m + 1, Q::zero());
            to_bernstein(&q, m)
        })
        .collect();
    let sign = if reduced[N - 1][0] < Q::zero() {
        -Q::one()
    } else {
        Q::one()
    };
    let out: Vec<[Q; N]> = (0..=m)
        .map(|i| std::array::from_fn(|k| &reduced[k][i] * &sign))
        .collect();
    // A positive denominator may have zero or negative Bernstein
    // coefficients at the lower degree: callers rely on strictly positive
    // control weights (affine controls, convex hull bounds), so the
    // original net is kept in that case.
    if out.iter().all(|c| c[N - 1] > Q::zero()) {
        out
    } else {
        controls.to_vec()
    }
}

#[cfg(test)]
mod common_factor_tests {
    use super::*;

    fn q(v: i64) -> Q {
        Q::from_integer(v.into())
    }

    /// A quarter circle (1 - t^2, 2t, 1 + t^2), multiplied by (1 + t): the
    /// common factor is removed exactly and the degree returns to two.
    #[test]
    fn a_linear_gauge_factor_is_removed_exactly() {
        let arc = vec![[q(1), q(0), q(1)], [q(1), q(1), q(1)], [q(0), q(2), q(2)]];
        let lifted = multiply_linear(&arc, &q(1), &q(2)).unwrap();
        assert_eq!(lifted.len(), 4);
        let reduced = remove_common_factor(&lifted);
        assert_eq!(reduced.len(), 3);
        for t in [Q::new(1.into(), 3.into()), Q::new(5.into(), 7.into())] {
            assert!(projectively_equal(
                &evaluate(&reduced, &t),
                &evaluate(&arc, &t)
            ));
        }
        // No common factor: unchanged.
        assert_eq!(remove_common_factor(&arc), arc);
    }

    /// H(t) = 3 (1 + t) (1, t, 1 - 2t + 2t^2): the reduced quadratic net has
    /// a zero middle weight although W > 0 on [0, 1]. The original net with
    /// positive weights is kept.
    #[test]
    fn a_reduction_with_a_nonpositive_weight_keeps_the_original_net() {
        let cubic = vec![
            [q(3), q(0), q(3)],
            [q(4), q(1), q(2)],
            [q(5), q(3), q(1)],
            [q(6), q(6), q(6)],
        ];
        assert_eq!(remove_common_factor(&cubic), cubic);
    }
}
