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

/// Compare X with p W without reducing two temporary rationals. Since
/// all three denominators are positive, clearing their product keeps
/// the sign even when X or p is negative, or W vanishes.
pub(crate) fn compare_weighted(x: &Q, p: &Q, w: &Q) -> std::cmp::Ordering {
    let a = x.numer() * p.denom() * w.denom();
    let b = p.numer() * w.numer() * x.denom();
    a.cmp(&b)
}

/// Positive fractional-linear change of parameter for a rational angular
/// quadratic with unit first and middle weights and last weight w. Multiplying
/// control i by k^i composes the map with k*t/(1-t+k*t). Try to give the last
/// control the relative primitive weight of the two unit radii. A reduced
/// Pythagorean triple may have lost a factor two. Correct for a large scale
/// difference by the nearest integer or reciprocal, keeping k near one.
/// This changes parameterization, so callers must apply it consistently
/// throughout a sweep and re-certify the surrounding maps.
pub(crate) fn arc_clock(start: &[Q; 3], end: &[Q; 3], w: &Q) -> Q {
    let denominator = |point: &[Q; 3]| point.iter().fold(BigInt::one(), |s, q| s.lcm(q.denom()));
    let square = Q::new(denominator(end), denominator(start)) / w;
    let two = Q::from_integer(2.into());
    for candidate in [&square, &(&square * &two), &(&square / &two)] {
        if let Some(k) = super::polynomial::rational_sqrt(candidate) {
            return if k >= Q::one() {
                &k / k.round()
            } else {
                &k * k.recip().round()
            };
        }
    }
    Q::one()
}

/// Does a tensor face equal its bilinear corner interpolant, including
/// the parameter correspondence? For a constant denominator, vanishing
/// second differences of the homogeneous coefficients in each direction
/// are necessary and sufficient. A varying gauge needs the complete
/// rational identity. Callers must never dehomogenize the net pointwise.
pub(crate) fn bilinear_trace(
    degrees: [usize; 2],
    net: &[[Q; 4]],
    corners: &[[Q; 4]; 4],
) -> Result<bool, &'static str> {
    let [p, r] = degrees;
    let size = p
        .checked_add(1)
        .and_then(|n| n.checked_mul(r.checked_add(1)?));
    if p == 0 || r == 0 || size != Some(net.len()) {
        return Err("invalid bilinear face net");
    }
    let w = &net[0][3];
    if !w.is_positive() || net.iter().any(|pt| &pt[3] != w) {
        return rational_tensor_equal([p, r, 0], net, [1, 1, 0], corners);
    }
    for (index, corner) in [0, r, p * (r + 1), net.len() - 1].into_iter().zip(corners) {
        if corner[3] != Q::one() {
            return rational_tensor_equal([p, r, 0], net, [1, 1, 0], corners);
        }
        if (0..3).any(|axis| corner[axis].clone() * w != net[index][axis]) {
            return Ok(false);
        }
    }
    let linear = |i: usize, k: usize| {
        (0..3).all(|axis| {
            let (a, b, c) = (&net[i][axis], &net[i + k][axis], &net[i + 2 * k][axis]);
            if a == b {
                c == b
            } else {
                a + c == b + b
            }
        })
    };
    Ok((0..net.len()).all(|i| {
        (i / (r + 1) + 2 > p || linear(i, r + 1)) && (i % (r + 1) + 2 > r || linear(i, 1))
    }))
}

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
    // Neighboring cells frequently use different primitive integer
    // gauges. A single positive constant factor on the *whole net* is
    // already a coefficient identity. Never normalize point by point.
    if first_degrees == second_degrees && !first.is_empty() && first.len() == second.len() {
        let (u, v) = (&first[0][3], &second[0][3]);
        let left = u.denom() * v.numer();
        let right = v.denom() * u.numer();
        if first
            .iter()
            .flatten()
            .zip(second.iter().flatten())
            .all(|(a, b)| a.numer() * b.denom() * &left == b.numer() * a.denom() * &right)
        {
            return Ok(true);
        }
    }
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

/// Clear the denominators of a homogeneous net with one positive factor.
pub(crate) fn integer_controls<const D: usize>(controls: &[[Q; D]]) -> Vec<[BigInt; D]> {
    let denominator = controls
        .iter()
        .flatten()
        .fold(BigInt::one(), |n, v| n.lcm(v.denom()));
    controls
        .iter()
        .map(|p| p.clone().map(|v| v.numer() * (&denominator / v.denom())))
        .collect()
}

/// Precompute a disk test for points on one rational Bezier arc.
/// Translating the numerator by the weight times the centre keeps
/// the denominator unchanged. Scale all coordinates by one common
/// positive integer. At t=a/b, the integer de Casteljau recurrence
/// introduces a further common factor b^degree. Both factors cancel
/// in the comparison X²+Y² <= radius² W².
pub(crate) fn disk_test(
    controls: &[[Q; 3]],
    centre: &[Q; 2],
    radius2: &Q,
) -> Result<impl Fn(&Q) -> bool, &'static str> {
    if controls.is_empty() || controls.iter().any(|h| h[2] <= Q::zero()) || radius2 < &Q::zero() {
        return Err("invalid positive-weight arc or disk");
    }
    let translated = controls
        .iter()
        .map(|[x, y, w]| [x - w * &centre[0], y - w * &centre[1], w.clone()])
        .collect::<Vec<_>>();
    let net = integer_controls(&translated);
    let radius2 = radius2.clone();
    Ok(move |parameter: &Q| {
        let a = parameter.numer();
        let other = parameter.denom() - a;
        let (left, _) = super::bezier::split_by(&net, |p, q| {
            std::array::from_fn::<_, 3, _>(|k| &p[k] * &other + &q[k] * a)
        });
        let [x, y, w] = &left[left.len() - 1];
        !w.is_zero() && (x * x + y * y) * radius2.denom() <= w * w * radius2.numer()
    })
}

fn encode_canonical(controls: &[[Q; 4]]) -> Result<Vec<[i128; 4]>, &'static str> {
    let integers = integer_controls(controls);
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
    fn exact_disk_comparisons_cover_both_sides_of_the_limit() {
        use num_traits::Signed;
        let q = |v: i64| Q::from_integer(v.into());
        let mut state = 0x5d11_9c83_u32;
        let mut next = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            Q::new(
                (i64::from(state % 3001) - 1500).into(),
                (state % 97 + 1).into(),
            )
        };
        let narrow = Q::new(1.into(), BigInt::one() << 260);
        for i in 0..50 {
            let controls: [[Q; 3]; 3] =
                std::array::from_fn(|_| [next(), next(), next().abs() + Q::one()]);
            let center = [next(), next()];
            let sample = next().abs();
            let t = match i {
                0 => Q::one(),
                1 => Q::zero(),
                _ => &sample / (Q::one() + &sample),
            };
            for pose in 0..3 {
                let scale = Q::new((7 + pose).into(), (2 * pose + 1).into());
                let shift = q(12 * pose);
                let world = |x: &Q, y: &Q, w: &Q| {
                    let a = &scale * x + &shift * w;
                    let b = &scale * y - &shift * w;
                    match pose {
                        0 => [a, b],
                        1 => [-b, a],
                        _ => [-a, -b],
                    }
                };
                let c = world(&center[0], &center[1], &Q::one());
                let net = controls.each_ref().map(|[x, y, w]| {
                    let [u, v] = world(x, y, w);
                    [u, v, w.clone()]
                });
                let s = Q::one() - &t;
                // Independent explicit quadratic Bernstein formula.
                let value = |k: usize| {
                    &net[0][k] * s.pow(2) + q(2) * &s * &t * &net[1][k] + &net[2][k] * t.pow(2)
                };
                let w = value(2);
                let d2 = (value(0) / &w - &c[0]).pow(2) + (value(1) / &w - &c[1]).pow(2);
                assert!(d2 > narrow);
                for (radius, expected) in [
                    (&d2 - &narrow, false),
                    (d2.clone(), true),
                    (&d2 + &narrow, true),
                ] {
                    let contains = disk_test(&net, &c, &radius).unwrap();
                    assert_eq!(contains(&t), expected);
                }
                for [x, y, w] in net {
                    for (data, cut) in [(&x, &c[0]), (&y, &c[1])] {
                        assert_eq!(compare_weighted(data, cut, &w), data.cmp(&(cut * &w)));
                        assert!(compare_weighted(&(cut * &w), cut, &w).is_eq());
                    }
                }
            }
        }
        let origin = [q(0), q(0)];
        let line = [[q(0), q(0), q(1)], [q(0), q(1), q(1)]];
        assert!(disk_test(&line, &origin, &q(0)).unwrap()(&q(0)));
        assert!(disk_test(&[], &origin, &q(0)).is_err());
        assert!(disk_test(&line, &origin, &q(-1)).is_err());
        let mut invalid = line;
        invalid[0][2] = q(0);
        assert!(disk_test(&invalid, &origin, &q(0)).is_err());
    }

    #[test]
    fn seeded_bilinear_traces_are_polynomial_identities_not_corner_tests() {
        let q = |v: i64| Q::from_integer(v.into());
        let mut seed = 0x106c_e37a_53d5_u64;
        for i in 0..50 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let d = [2 + i % 5, 2 + i / 5 % 5];
            let t = q((seed as i32) as i64);
            let s = Q::new((1 + (seed >> 16) % 101).into(), (1 + seed % 613).into());
            let w = Q::new((1 + seed % 100).into(), (1 + (seed >> 40) % 61).into());
            let chart = |u: &Q, v: &Q| {
                let mut h = [&t + &s * u, -&t + &s * v, &t + &s * u * v, Q::one()];
                h[..3].rotate_left(i % 3);
                h
            };
            let corners = [[0, 0], [0, 1], [1, 0], [1, 1]].map(|[a, b]| chart(&q(a), &q(b)));
            let mut net = Vec::new();
            for a in 0..=d[0] {
                for b in 0..=d[1] {
                    let u = Q::new(a.into(), d[0].into());
                    let v = Q::new(b.into(), d[1].into());
                    net.push(chart(&u, &v).map(|x| x * &w));
                }
            }
            assert_eq!(bilinear_trace(d, &net, &corners), Ok(true));
            // The chosen interior basis function is positive at the centre.
            // No perturbation, however small, can preserve the same chart.
            let k = d[1] + 2;
            net[k][i % 3] += &s / q(1 << 32);
            assert_eq!(bilinear_trace(d, &net, &corners), Ok(false));
            net[k][i % 3] -= &s / q(1 << 32);
            net[k][3] = Q::zero();
            assert!(bilinear_trace(d, &net, &corners).is_err());
        }
    }

    #[test]
    fn bilinear_trace_keeps_a_genuine_nonconstant_gauge() {
        // (1+u)(u,v,u*v,1) of degree (2,1) after multiplication by 2.
        let q = |v: i32| Q::from_integer(v.into());
        let mut net = [
            [0, 0, 0, 2],
            [0, 2, 0, 2],
            [1, 0, 0, 3],
            [1, 3, 1, 3],
            [4, 0, 0, 4],
            [4, 4, 4, 4],
        ]
        .map(|h| h.map(q));
        let corners = [[0, 0, 0, 1], [0, 1, 0, 1], [1, 0, 0, 1], [1, 1, 1, 1]].map(|h| h.map(q));
        assert_eq!(bilinear_trace([2, 1], &net, &corners), Ok(true));
        net[3][3] = q(4);
        assert_eq!(bilinear_trace([2, 1], &net, &corners), Ok(false));
    }

    #[test]
    fn rational_clock_keeps_the_entire_oriented_arc() {
        use super::super::{bezier::evaluate, vector::dot3_q};
        let mut seed = 0x4c0c_u64;
        let mut sample = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let d = 201 + (seed >> 32) % 7919;
            Q::new((seed % d).into(), d.into())
        };
        let mut changed = false;
        for i in 0..50 {
            let at = |t: &Q| {
                let z = t * t;
                let d = Q::one() + &z;
                let mut v = [(Q::one() - z) / &d, (t + t) / d, Q::zero()];
                v.rotate_right(i % 3);
                v
            };
            let (x, y) = (sample(), sample());
            let (a, b) = (at(&x), at(&y));
            let w = (Q::one() + Q::one()) / (Q::one() + dot3_q(&a, &b));
            let k = arc_clock(&a, &b, &w);
            assert!(k.is_positive());
            changed |= !k.is_one();
            let lift = |p: &[Q; 3], s: &Q| [&p[0] * s, &p[1] * s, &p[2] * s, s.clone()];
            let mid = std::array::from_fn(|j| (&a[j] + &b[j]) / (Q::one() + dot3_q(&a, &b)));
            let net = [
                lift(&a, &Q::one()),
                lift(&mid, &k),
                lift(&b, &(&w * &k * &k)),
            ];
            // Homogeneous implicit defect has degree four. Five distinct
            // rational parameters determine it and the cross-products.
            for j in 0..=4 {
                let t = Q::new(j.into(), 4.into());
                let h = evaluate(&net, &t);
                assert!(h[3].is_positive());
                let p = std::array::from_fn(|j| &h[j] / &h[3]);
                assert_eq!(dot3_q(&p, &p), Q::one());
                let s = &k * &t / (Q::one() - &t + &k * &t);
                let old = [lift(&a, &Q::one()), lift(&mid, &Q::one()), lift(&b, &w)];
                let q = evaluate(&old, &s);
                assert_eq!(p, std::array::from_fn(|j| &q[j] / &q[3]));
            }
        }
        assert!(changed);
    }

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
