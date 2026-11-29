//! Shared checked arithmetic for exact geometric predicates.

use std::cmp::Ordering;

/// Greatest common divisor of signed integers, including `i128::MIN`.
pub fn gcd_i128(a: i128, b: i128) -> u128 {
    let (mut a, mut b) = (a.unsigned_abs(), b.unsigned_abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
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
