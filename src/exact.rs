//! Shared checked arithmetic for exact geometric predicates.

pub(crate) mod affine_constraints;
pub mod bezier;
pub(crate) mod convex;
pub(crate) mod enclosure;
pub(crate) mod finite_decimal;
pub mod frame;
pub(crate) mod graph;
pub(crate) mod integration;
pub(crate) mod moving;
pub mod nurbs;
pub(crate) mod outward;
pub mod planar;
pub(crate) mod polynomial;
pub(crate) mod projective;
pub(crate) mod pullback;
pub(crate) mod regular;
pub mod ruled_plane;
pub mod ruled_strip;
pub(crate) mod section_bound;
pub(crate) mod speed;
pub mod spline;
pub mod spline_tensor;
pub(crate) mod sweep;
pub(crate) mod tensor_jacobian;
pub(crate) mod tensor_subdivision;
pub mod vector;

use std::cmp::Ordering;

/// Widen a canonical knot or subdomain endpoint. Ratio already guarantees a
/// reduced representation with strictly positive denominator.
pub(crate) fn expand_ratio(value: crate::constraint_system::Ratio) -> bezier::Q {
    bezier::Q::new_raw(value.numerator().into(), value.denominator().into())
}

pub(crate) fn store_ratio(
    value: &bezier::Q,
) -> Result<crate::constraint_system::Ratio, &'static str> {
    use num_traits::ToPrimitive;
    crate::constraint_system::Ratio::new(
        value
            .numer()
            .to_i128()
            .ok_or("parameter numerator exceeds i128")?,
        value
            .denom()
            .to_i128()
            .ok_or("parameter denominator exceeds i128")?,
    )
}

/// Incremental rank of exact rows with a fixed number of columns.
#[derive(Default)]
pub struct RowBasis<const N: usize>(affine_constraints::System<0>);

impl<const N: usize> RowBasis<N> {
    pub fn insert(&mut self, row: [bezier::Q; N]) -> Result<(), &'static str> {
        self.0.impose(row.into_iter().enumerate().collect(), [])
    }

    pub fn rank(&self) -> usize {
        self.0.rank()
    }
}

/// Greatest common divisor of signed integers, including `i128::MIN`.
pub fn gcd_i128(a: i128, b: i128) -> u128 {
    gcd_u128(a.unsigned_abs(), b.unsigned_abs())
}

/// Divide by a positive GCD without overflowing on the `i128::MIN` case.
pub fn divide_by_gcd(value: i128, divisor: u128) -> Result<i128, &'static str> {
    if divisor == 0 {
        return Err("zero exact divisor");
    }
    if divisor == (1_u128 << 127) {
        return if value == 0 || value == i128::MIN {
            Ok(value / i128::MIN)
        } else {
            Err("nonintegral exact division")
        };
    }
    let divisor = i128::try_from(divisor).map_err(|_| "exact divisor exceeds i128")?;
    if value % divisor != 0 {
        return Err("nonintegral exact division");
    }
    value.checked_div(divisor).ok_or("exact division overflow")
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// Remove the common integer scale from a homogeneous net.
pub fn normalize_homogeneous<const N: usize>(
    controls: &[[i128; N]],
) -> Result<Vec<[i128; N]>, &'static str> {
    let divisor = controls
        .iter()
        .flatten()
        .copied()
        .fold(0_u128, |gcd, value| gcd_u128(gcd, value.unsigned_abs()));
    if divisor == 0 {
        return Err("zero homogeneous control net");
    }
    controls
        .iter()
        .map(|point| {
            let mut normalized = [0; N];
            for (out, value) in normalized.iter_mut().zip(point) {
                *out = divide_by_gcd(*value, divisor)?;
            }
            Ok(normalized)
        })
        .collect()
}

/// Reduce one whole homogeneous net before checking the storage range.
/// The caller supplies the original error for an invalid net and for each
/// component (some constructors distinguish positions from weights).
pub(crate) fn homogeneous_i64<const N: usize>(
    controls: &[[i128; N]],
    invalid: &'static str,
    overflow: [&'static str; N],
) -> Result<Vec<[i64; N]>, &'static str> {
    normalize_homogeneous(controls)
        .map_err(|_| invalid)?
        .into_iter()
        .map(|point| {
            let mut out = [0; N];
            for i in 0..N {
                out[i] = i64::try_from(point[i]).map_err(|_| overflow[i])?;
            }
            Ok(out)
        })
        .collect()
}

/// Half of a quadratic Bezier row in a common integer gauge 4. Internal
/// callers use i64 inputs widened before arithmetic or rails constructed
/// from i32 dimensions (all components strictly below 2^125 in magnitude).
pub(crate) fn quadratic_half<const N: usize>(
    [a, b, c]: [[i128; N]; 3],
    second: bool,
) -> [[i128; N]; 3] {
    let mid = std::array::from_fn(|k| a[k] + 2 * b[k] + c[k]);
    if second {
        [
            mid,
            std::array::from_fn(|k| 2 * (b[k] + c[k])),
            c.map(|x| 4 * x),
        ]
    } else {
        [
            a.map(|x| 4 * x),
            std::array::from_fn(|k| 2 * (a[k] + b[k])),
            mid,
        ]
    }
}

/// Restrict the last (linear) direction of a validated homogeneous net
/// to heights z/height. Keep one common factor height for the full net.
/// Each sum of two i64 by (widened) i32 products fits in i128.
pub(crate) fn linear_layer<const N: usize>(
    controls: &[[i64; N]],
    height: i32,
    z: [i32; 2],
) -> Result<Vec<[i128; N]>, &'static str> {
    if height <= 0
        || z[0] < 0
        || z[0] >= z[1]
        || z[1] > height
        || controls.is_empty()
        || controls.len() % 2 != 0
    {
        return Err("invalid linear net or layer");
    }
    let h = i128::from(height);
    let mut result = Vec::with_capacity(controls.len());
    for endpoints in controls.chunks_exact(2) {
        for t in z.map(i128::from) {
            result.push(std::array::from_fn(|k| {
                (h - t) * i128::from(endpoints[0][k]) + t * i128::from(endpoints[1][k])
            }));
        }
    }
    Ok(result)
}

/// Normalize each projective point independently, for point or corner keys.
pub fn normalize_homogeneous_points<const N: usize>(
    points: &[[i128; N]],
) -> Result<Vec<[i128; N]>, &'static str> {
    points
        .iter()
        .map(|point| {
            normalize_homogeneous(std::slice::from_ref(point))?
                .into_iter()
                .next()
                .ok_or("empty homogeneous point")
        })
        .collect()
}

/// Return whether homogeneous controls contain three projectively
/// non-collinear points, using exact integer minors.
pub fn homogeneous_controls_span_surface(controls: &[[i128; 4]]) -> bool {
    use num_bigint::BigInt;
    use num_traits::Zero;

    for first in 0..controls.len() {
        for second in first + 1..controls.len() {
            for third in second + 1..controls.len() {
                let a = controls[first].map(BigInt::from);
                let b = controls[second].map(BigInt::from);
                let c = controls[third].map(BigInt::from);
                for x in 0..4 {
                    for y in x + 1..4 {
                        for z in y + 1..4 {
                            let minor = &a[x] * (&b[y] * &c[z] - &b[z] * &c[y])
                                - &a[y] * (&b[x] * &c[z] - &b[z] * &c[x])
                                + &a[z] * (&b[x] * &c[y] - &b[y] * &c[x]);
                            if !minor.is_zero() {
                                return true;
                            }
                        }
                    }
                }
            }
        }
    }
    false
}

/// Degree-elevate a tensor-product face net uniformly in both axes.
pub fn elevate_tensor_face<const N: usize>(
    mut degree: [usize; 2],
    mut controls: Vec<[i128; N]>,
    target_degree: usize,
) -> Result<([usize; 2], Vec<[i128; N]>), &'static str> {
    let expected_count = degree[0]
        .checked_add(1)
        .and_then(|u| degree[1].checked_add(1).and_then(|v| u.checked_mul(v)))
        .ok_or("tensor face elevation size overflow")?;
    if controls.len() != expected_count || degree.iter().any(|&d| d > target_degree) {
        return Err("invalid tensor face degree elevation input");
    }
    for axis in 0..2 {
        while degree[axis] < target_degree {
            let mut elevated_degree = degree;
            elevated_degree[axis] = elevated_degree[axis]
                .checked_add(1)
                .ok_or("tensor face degree overflow")?;
            let n = i128::try_from(elevated_degree[axis])
                .map_err(|_| "tensor face degree exceeds i128")?;
            let capacity = elevated_degree[0]
                .checked_add(1)
                .and_then(|u| {
                    elevated_degree[1]
                        .checked_add(1)
                        .and_then(|v| u.checked_mul(v))
                })
                .ok_or("tensor face elevation size overflow")?;
            let mut elevated = Vec::with_capacity(capacity);
            for i in 0..=elevated_degree[0] {
                for j in 0..=elevated_degree[1] {
                    let mut previous = [i, j];
                    let mut next = previous;
                    let k = previous[axis];
                    previous[axis] = k.saturating_sub(1);
                    next[axis] = k.min(elevated_degree[axis] - 1);
                    let at = |[u, v]: [usize; 2]| u * (degree[1] + 1) + v;
                    let a = controls[at(previous)];
                    let b = controls[at(next)];
                    let k = i128::try_from(k).map_err(|_| "tensor face index exceeds i128")?;
                    let mut point = [0; N];
                    for component in 0..N {
                        let left = k
                            .checked_mul(a[component])
                            .ok_or("tensor face elevation overflow")?;
                        let right = (n - k)
                            .checked_mul(b[component])
                            .ok_or("tensor face elevation overflow")?;
                        point[component] = left
                            .checked_add(right)
                            .ok_or("tensor face elevation overflow")?;
                    }
                    elevated.push(point);
                }
            }
            degree = elevated_degree;
            controls = elevated;
        }
    }
    Ok((degree, normalize_homogeneous(&controls)?))
}

/// Compare homogeneous nets modulo one common positive integer scale.
pub fn homogeneous_nets_equal<const N: usize>(
    first: &[[i128; N]],
    second: &[[i128; N]],
) -> Result<bool, &'static str> {
    if first.len() != second.len() {
        return Ok(false);
    }
    Ok(normalize_homogeneous(first)? == normalize_homogeneous(second)?)
}

/// Prove that a homogeneous quadratic form vanishes on an entire rational
/// Bézier span. The identity is checked from the exact Bernstein product
/// coefficients; no parameter samples are used.
///
/// `controls` contains the homogeneous control vectors of one Bézier span and
/// `form` is the matrix in `H(t)^T form H(t)`. The degree is bounded to keep
/// coefficient growth and work predictable for geometry predicates.
pub fn homogeneous_quadratic_form_vanishes_on_bezier(
    controls: &[[i128; 4]],
    form: &[[crate::constraint_system::Ratio; 4]; 4],
) -> Result<bool, &'static str> {
    use crate::constraint_system::Ratio;

    let degree = controls
        .len()
        .checked_sub(1)
        .ok_or("empty homogeneous Bézier control net")?;
    if degree > 32 {
        return Err("homogeneous Bézier degree exceeds exact predicate budget");
    }
    let product_degree = degree
        .checked_mul(2)
        .ok_or("homogeneous Bézier degree overflow")?;
    let binomial = checked_binomial_table(product_degree)?;
    let mut coefficients = vec![Ratio::zero(); product_degree + 1];

    for (i, first) in controls.iter().enumerate() {
        for (j, second) in controls.iter().enumerate() {
            let coefficient_index = i + j;
            let numerator = binomial[degree][i]
                .checked_mul(binomial[degree][j])
                .ok_or("quadratic-form Bernstein coefficient overflow")?;
            let numerator = i128::try_from(numerator)
                .map_err(|_| "quadratic-form Bernstein coefficient overflow")?;
            let denominator = i128::try_from(binomial[product_degree][coefficient_index])
                .map_err(|_| "quadratic-form Bernstein coefficient overflow")?;
            let product_weight = Ratio::new(numerator, denominator)?;
            let mut polarized_value = Ratio::zero();

            for row in 0..4 {
                let first_value = Ratio::new(first[row], 1)?;
                for column in 0..4 {
                    let second_value = Ratio::new(second[column], 1)?;
                    let term = form[row][column]
                        .checked_mul(first_value)?
                        .checked_mul(second_value)?;
                    polarized_value = polarized_value.checked_add(term)?;
                }
            }

            let contribution = product_weight.checked_mul(polarized_value)?;
            coefficients[coefficient_index] =
                coefficients[coefficient_index].checked_add(contribution)?;
        }
    }

    let zero = Ratio::zero();
    Ok(coefficients.iter().all(|coefficient| *coefficient == zero))
}

fn checked_binomial_table(max_n: usize) -> Result<Vec<Vec<u128>>, &'static str> {
    let mut table = vec![vec![0_u128; max_n + 1]; max_n + 1];
    for n in 0..=max_n {
        table[n][0] = 1;
        table[n][n] = 1;
        for k in 1..n {
            table[n][k] = table[n - 1][k - 1]
                .checked_add(table[n - 1][k])
                .ok_or("binomial coefficient overflow")?;
        }
    }
    Ok(table)
}

/// The rational with the smallest denominator (then the smallest absolute
/// numerator) in the closed interval `[lo, hi]`, by the continued-fraction
/// (Stern-Brocot) recursion. Used to choose free parameters, such as knot
/// values constrained only by inequalities, without needless denominators.
/// Returns `None` when `lo > hi`.
pub fn simplest_rational_between(
    lo: &num_rational::BigRational,
    hi: &num_rational::BigRational,
) -> Option<num_rational::BigRational> {
    use num_rational::BigRational as Q;
    use num_traits::{One, Signed, Zero};
    if lo > hi {
        return None;
    }
    if lo.is_negative() && hi.is_positive() || lo.is_zero() || hi.is_zero() {
        return Some(Q::zero());
    }
    if hi.is_negative() {
        return simplest_rational_between(&-hi, &-lo).map(|x| -x);
    }
    // 0 < lo <= hi
    let floor = lo.floor();
    if floor == *lo {
        return Some(floor);
    }
    let next = &floor + Q::one();
    if next <= *hi {
        return Some(next);
    }
    // lo and hi share the integer part; recurse on the reciprocal remainders.
    let inner =
        simplest_rational_between(&(Q::one() / (hi - &floor)), &(Q::one() / (lo - &floor)))?;
    Some(floor + Q::one() / inner)
}

#[cfg(test)]
mod homogeneous_quadratic_form_tests {
    use super::homogeneous_quadratic_form_vanishes_on_bezier;
    use crate::constraint_system::Ratio;

    fn unit_circle_form() -> [[Ratio; 4]; 4] {
        let zero = Ratio::zero();
        let one = Ratio::one();
        let minus_one = Ratio::new(-1, 1).unwrap();
        [
            [one, zero, zero, zero],
            [zero, one, zero, zero],
            [zero, zero, one, zero],
            [zero, zero, zero, minus_one],
        ]
    }

    #[test]
    fn proves_a_rational_quadratic_circle_identity_on_the_whole_span() {
        let circle_arc = [[3, -4, 0, 5], [5, 0, 0, 3], [3, 4, 0, 5]];
        assert!(
            homogeneous_quadratic_form_vanishes_on_bezier(&circle_arc, &unit_circle_form())
                .unwrap()
        );

        let perturbed = [[3, -4, 0, 5], [6, 0, 0, 3], [3, 4, 0, 5]];
        assert!(
            !homogeneous_quadratic_form_vanishes_on_bezier(&perturbed, &unit_circle_form())
                .unwrap()
        );
    }

    #[test]
    fn rejects_empty_and_over_budget_control_nets() {
        assert!(homogeneous_quadratic_form_vanishes_on_bezier(&[], &unit_circle_form()).is_err());
        let controls = vec![[1_i128, 0, 0, 1]; 34];
        assert!(
            homogeneous_quadratic_form_vanishes_on_bezier(&controls, &unit_circle_form()).is_err()
        );
    }
}

/// Compare positive rational numbers without forming potentially overflowing
/// cross-products.
pub fn compare_positive_rationals(
    mut a: u128,
    mut b: u128,
    mut c: u128,
    mut d: u128,
) -> Result<Ordering, &'static str> {
    if a == 0 || b == 0 || c == 0 || d == 0 {
        return Err("rational comparison requires positive values");
    }
    let mut reversed = false;
    loop {
        let (qa, qc) = (a / b, c / d);
        if qa != qc {
            let order = qa.cmp(&qc);
            return Ok(if reversed { order.reverse() } else { order });
        }
        let (ra, rc) = (a % b, c % d);
        if ra == 0 || rc == 0 {
            let order = match (ra == 0, rc == 0) {
                (true, true) => Ordering::Equal,
                (true, false) => Ordering::Less,
                (false, true) => Ordering::Greater,
                (false, false) => return Err("invalid rational comparison remainder state"),
            };
            return Ok(if reversed { order.reverse() } else { order });
        }
        (a, b, c, d) = (b, ra, d, rc);
        reversed = !reversed;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gcd_and_normalization_handle_signed_limit() {
        assert_eq!(gcd_i128(i128::MIN, 0), 1_u128 << 127);
        assert_eq!(
            normalize_homogeneous(&[[i128::MIN, 0], [0, i128::MIN]]).unwrap(),
            vec![[1, 0], [0, 1]]
        );
    }

    #[test]
    fn common_net_storage_keeps_relative_weights_and_primitive_gauge() {
        let mut seed = 0x5821bf_u64;
        for k in 1..=50_i64 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let a = (seed >> 40) as i64;
            // Weights k and k+1 prove primitivity, irrespective of placement.
            for (shift, scale, turn) in [([0; 3], 1, 0), ([-17, 7, 5], 3, 1)] {
                let expected = [k, k + 1].map(|w| {
                    let mut p = [a - w, -a, k];
                    p.rotate_left(turn);
                    let [x, y, z] = std::array::from_fn(|i| (scale * p[i] + shift[i]) * w);
                    [x, y, z, w]
                });
                let net = expected.map(|p| p.map(|x| i128::from(x) << 72));
                assert_eq!(
                    homogeneous_i64(&net, "invalid", ["overflow"; 4]).unwrap(),
                    expected
                );
            }
        }
        let errors = ["coordinate", "coordinate", "weight"];
        let store = |p| homogeneous_i64(&[p], "empty", errors);
        assert_eq!(store([0; 3]), Err("empty"));
        assert_eq!(store([i128::MIN, 0, 1]), Err("coordinate"));
        assert_eq!(store([0, 1, 1_i128 << 63]), Err("weight"));
        assert_eq!(
            store([i128::MIN, 0, 1_i128 << 64]),
            Ok(vec![[i64::MIN, 0, 1]])
        );
    }

    #[test]
    fn zero_net_is_rejected() {
        assert!(normalize_homogeneous(&[[0_i128; 4]]).is_err());
    }

    #[test]
    fn point_normalization_keeps_independent_projective_scales() {
        let points = [[2, 0, 0, 2], [0, 6, 0, 6]];
        assert_eq!(
            normalize_homogeneous_points(&points).unwrap(),
            vec![[1, 0, 0, 1], [0, 1, 0, 1]]
        );
        assert_ne!(
            normalize_homogeneous(&points).unwrap(),
            vec![[1, 0, 0, 1], [0, 1, 0, 1]]
        );
    }

    #[test]
    fn positive_rational_comparison_avoids_cross_product_overflow() {
        assert_eq!(
            compare_positive_rationals(u128::MAX, u128::MAX - 1, u128::MAX - 1, u128::MAX).unwrap(),
            Ordering::Greater
        );
        assert_eq!(
            compare_positive_rationals(1, 2, 2, 3).unwrap(),
            Ordering::Less
        );
        assert!(compare_positive_rationals(1, 0, 1, 1).is_err());
    }

    #[test]
    fn tensor_face_elevation_preserves_projective_net() {
        let controls = vec![[0_i128, 0, 0, 1], [0, 1, 0, 1], [1, 0, 0, 1], [1, 1, 0, 1]];
        let (degree, elevated) = elevate_tensor_face([1, 1], controls.clone(), 3).unwrap();
        assert_eq!(degree, [3, 3]);
        let scaled = elevated
            .iter()
            .map(|point| point.map(|value| value * 3))
            .collect::<Vec<_>>();
        assert!(homogeneous_nets_equal(&elevated, &scaled).unwrap());
        let corners = [elevated[0], elevated[3], elevated[12], elevated[15]];
        assert_eq!(
            normalize_homogeneous_points(&corners).unwrap(),
            normalize_homogeneous_points(&controls).unwrap()
        );
        assert!(elevate_tensor_face([1, 1], vec![[i128::MAX; 4]; 4], 2).is_err());
    }
}

/// Exact parallelism of rational three-vectors (zero vectors included).
pub(crate) fn rational_vectors_parallel(
    a: &[num_rational::BigRational; 3],
    b: &[num_rational::BigRational; 3],
) -> bool {
    [(0, 1), (0, 2), (1, 2)]
        .iter()
        .all(|&(i, j)| &a[i] * &b[j] == &a[j] * &b[i])
}

#[cfg(test)]
mod simplest_rational_tests {
    use super::simplest_rational_between;
    use num_rational::BigRational as Q;
    use num_traits::{ToPrimitive, Zero};

    fn q(n: i64, d: i64) -> Q {
        Q::new(n.into(), d.into())
    }

    #[test]
    fn known_intervals() {
        assert_eq!(simplest_rational_between(&q(1, 3), &q(1, 2)), Some(q(1, 2)));
        assert_eq!(
            simplest_rational_between(&q(30, 100), &q(34, 100)),
            Some(q(1, 3))
        );
        assert_eq!(simplest_rational_between(&q(7, 5), &q(7, 5)), Some(q(7, 5)));
        assert_eq!(
            simplest_rational_between(&q(-3, 4), &q(1, 4)),
            Some(Q::zero())
        );
        assert_eq!(
            simplest_rational_between(&q(-34, 100), &q(-30, 100)),
            Some(q(-1, 3))
        );
        assert_eq!(simplest_rational_between(&q(2, 1), &q(1, 1)), None);
        let knot = q(15161506067, 15272357046);
        let near = simplest_rational_between(&(&knot - q(1, 1000)), &knot).unwrap();
        assert!(near <= knot && near >= &knot - q(1, 1000));
        assert!(near.denom().bits() < 12);
    }

    /// The result lies in the interval and no rational with a smaller
    /// denominator does (brute force over small denominators).
    #[test]
    fn minimal_denominator_on_generated_intervals() {
        let mut state = 0x5ee1_u64;
        let mut next = |limit: i64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 33) % limit as u64) as i64
        };
        for _ in 0..500 {
            let a = q(next(2000) - 1000, 1 + next(97));
            let b = &a + q(next(50), 1 + next(997));
            let x = simplest_rational_between(&a, &b).unwrap();
            assert!(a <= x && x <= b, "{a} {b} {x}");
            let d = x.denom().to_i64().unwrap();
            for den in 1..d {
                let lo = (&a * q(den, 1)).ceil();
                assert!(
                    Q::from_integer(lo.to_integer()) > &b * q(den, 1),
                    "denominator {den} fits in [{a}, {b}] but result is {x}"
                );
            }
        }
    }
}
