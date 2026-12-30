//! Tensor-line traversal; all geometric arithmetic remains in shared operators.

mod extraction;

use super::{
    bezier::Q,
    spline::{Result, SplineError, MAX_CONTROLS},
};

pub fn index(shape: [usize; 3], at: [usize; 3]) -> usize {
    (at[0] * shape[1] + at[1]) * shape[2] + at[2]
}

pub fn coordinates(shape: [usize; 3]) -> impl Iterator<Item = [usize; 3]> {
    (0..shape[0])
        .flat_map(move |i| (0..shape[1]).flat_map(move |j| (0..shape[2]).map(move |k| [i, j, k])))
}

pub(crate) fn control_count(shape: [usize; 3]) -> Result<usize> {
    let count = shape
        .into_iter()
        .try_fold(1usize, |n, d| n.checked_mul(d))
        .ok_or(SplineError::BudgetExceeded)?;
    if shape.contains(&0) {
        return Err(SplineError::InvalidShape);
    }
    if count > MAX_CONTROLS {
        return Err(SplineError::BudgetExceeded);
    }
    Ok(count)
}

pub fn map_axis<const N: usize>(
    shape: [usize; 3],
    controls: &[[Q; N]],
    axis: usize,
    mut operation: impl FnMut(&[[Q; N]]) -> Result<Vec<[Q; N]>>,
) -> Result<([usize; 3], Vec<[Q; N]>)> {
    if axis >= 3 {
        return Err(SplineError::InvalidAxis);
    }
    if control_count(shape)? != controls.len() {
        return Err(SplineError::InvalidShape);
    }
    let mut lines = shape;
    lines[axis] = 1;
    let mut result = Vec::new();
    let mut new_shape = shape;
    for mut at in coordinates(lines) {
        let line: Vec<_> = (0..shape[axis])
            .map(|i| {
                at[axis] = i;
                controls[index(shape, at)].clone()
            })
            .collect();
        let next = operation(&line)?;
        if result.is_empty() {
            new_shape[axis] = next.len();
            result =
                vec![std::array::from_fn(|_| Q::from_integer(0.into())); control_count(new_shape)?];
        } else if next.len() != new_shape[axis] {
            return Err(SplineError::InvalidShape);
        }
        for (i, point) in next.into_iter().enumerate() {
            at[axis] = i;
            result[index(new_shape, at)] = point;
        }
    }
    Ok((new_shape, result))
}

/// Recover the homogeneous coefficients of piecewise tensor polynomials
/// of known degrees. The caller must establish the degree bounds. Distinct
/// rational stations on each interval give an exact change of basis.
pub(crate) fn interpolate_pieces<const N: usize>(
    degrees: [usize; 3],
    breaks: &[Vec<Q>; 3],
    mut value: impl FnMut([Q; 3]) -> std::result::Result<[Q; N], &'static str>,
) -> std::result::Result<([usize; 3], Vec<[Q; N]>), &'static str> {
    use num_traits::{One, Zero};
    let mut stations: [Vec<Q>; 3] = std::array::from_fn(|_| vec![Q::zero()]);
    for (a, &d) in degrees.iter().enumerate() {
        if d == 0
            || d > super::spline::MAX_DEGREE
            || breaks[a].first() != Some(&Q::zero())
            || breaks[a].last() != Some(&Q::one())
        {
            return Err("invalid extraction domain");
        }
        for w in breaks[a].windows(2) {
            if w[0] >= w[1] {
                return Err("nonincreasing polynomial breaks");
            }
            for i in 1..=d {
                stations[a].push(&w[0] + (&w[1] - &w[0]) * Q::new(i.into(), d.into()));
            }
        }
    }
    let shape = std::array::from_fn(|i| stations[i].len());
    control_count(shape).map_err(|_| "interpolation storage")?;
    let mut data = coordinates(shape)
        .map(|p| value(std::array::from_fn(|a| stations[a][p[a]].clone())))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    for (a, &d) in degrees.iter().enumerate() {
        if d == 1 {
            continue;
        }
        let basis = extraction::Extraction::at(d)?;
        (_, data) = map_axis(shape, &data, a, |line| {
            let mut result = vec![];
            for start in (0..line.len() - 1).step_by(d) {
                let coefficients = basis.apply(&line[start..=start + d]);
                result.extend(coefficients.into_iter().skip(usize::from(start > 0)));
            }
            Ok(result)
        })
        .map_err(|_| "invalid homogeneous tensor interpolation")?;
    }
    Ok((shape, data))
}

fn sample_matrix(d: usize) -> Vec<super::affine_constraints::Row> {
    use super::bezier::evaluate;
    use num_traits::{One, Zero};
    let mut basis = vec![];
    for i in 0..=d {
        let t = Q::new(i.into(), d.into());
        let mut row = super::affine_constraints::Row::new();
        for j in 0..=d {
            let mut b = vec![[Q::zero()]; d + 1];
            b[j][0] = Q::one();
            row.insert(j, evaluate(&b, &t)[0].clone());
        }
        basis.push(row)
    }
    basis
}

/// Exact Bernstein coefficients at equally spaced rational stations.
pub(crate) fn interpolate_line<const N: usize>(
    samples: &[[Q; N]],
) -> std::result::Result<Vec<[Q; N]>, &'static str> {
    if samples.len() < 2 || samples.len() > super::spline::MAX_DEGREE + 1 {
        return Err("invalid interpolation degree");
    }
    Ok(extraction::Extraction::at(samples.len() - 1)?.apply(samples))
}

/// Remove redundant station degree in a single tensor Bézier span.
/// Retain at least degree one and verify every line by exact re-elevation.
pub(crate) fn compact_bezier_axis<const N: usize>(
    shape: [usize; 3],
    controls: &[[Q; N]],
    axis: usize,
) -> Result<([usize; 3], Vec<[Q; N]>)> {
    use super::{
        bezier,
        polynomial::{bernstein_to_power, degree, power_to_bernstein},
    };
    let mut target = 1;
    let powers = |line: &[[Q; N]], k: usize| {
        bernstein_to_power(&line.iter().map(|h| h[k].clone()).collect::<Vec<_>>())
    };
    map_axis(shape, controls, axis, |line| {
        for k in 0..N {
            target = target.max(degree(&powers(line, k)))
        }
        Ok(line.to_vec())
    })?;
    map_axis(shape, controls, axis, |line| {
        let columns = (0..N)
            .map(|k| {
                power_to_bernstein(&powers(line, k), target)
                    .map_err(|_| SplineError::DegreeReduction)
            })
            .collect::<Result<Vec<_>>>()?;
        let reduced: Vec<_> = (0..=target)
            .map(|i| std::array::from_fn(|k| columns[k][i].clone()))
            .collect();
        if bezier::elevate(&reduced, line.len() - 1).map_err(|_| SplineError::DegreeReduction)?
            != line
        {
            return Err(SplineError::DegreeReduction);
        }
        Ok(reduced)
    })
}

/// Join equal-length Bezier pieces with degree minus one copies of each
/// interior knot. Reinsertion restores both shared endpoints by averaging
/// the adjacent poles. Check the inverse on every homogeneous line.
pub(crate) fn join_uniform_c1<const N: usize>(
    shape: [usize; 3],
    controls: &[[Q; N]],
    axis: usize,
    degree: usize,
) -> Result<([usize; 3], Vec<[Q; N]>)> {
    if !(2..=super::spline::MAX_DEGREE).contains(&degree) {
        return Err(SplineError::InvalidDegree);
    }
    let n = degree + 1;
    map_axis(shape, controls, axis, |line| {
        if line.len() % n != 0 {
            return Err(SplineError::InvalidShape);
        }
        let mut out = Vec::new();
        for j in (0..line.len()).step_by(n) {
            if j > 0
                && (line[j] != line[j - 1]
                    || (0..N)
                        .any(|k| &line[j][k] + &line[j][k] != &line[j - 2][k] + &line[j + 1][k]))
            {
                return Err(SplineError::KnotRemovalFailed);
            }
            let start = j + usize::from(j > 0);
            let stop = j + n - usize::from(j + n < line.len());
            out.extend_from_slice(&line[start..stop]);
        }
        Ok(out)
    })
}

/// Evaluate a multilinear control net with corner bits in xyz order.
pub(crate) fn trilinear<const N: usize>(corners: &[[Q; N]; 8], t: [&Q; 3]) -> [Q; N] {
    use num_traits::{One, Zero};
    // A boundary site uses only the corners of its containing face,
    // edge or vertex. Pair the factors once for each axis.
    let factors = t.map(|u| [Q::one() - u, u.clone()]);
    let mut point = std::array::from_fn(|_| Q::zero());
    for (i, p) in corners.iter().enumerate() {
        let w = std::array::from_fn::<_, 3, _>(|a| &factors[a][(i >> a) & 1]);
        if w.iter().any(|u| u.is_zero()) {
            continue;
        }
        let mut active = w.into_iter().filter(|v| !v.is_one());
        let Some(first) = active.next() else {
            return p.clone();
        };
        let product = active.fold(first.clone(), |x, y| x * y);
        super::vector::add_scaled(&mut point, p, &product);
    }
    point
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::array::from_fn;

    /// A dense tensor product is an independent reference for sparse
    /// accumulation and for the optimized endpoint cases. Include weights,
    /// extrapolation, zero entries and negative control coordinates.
    #[test]
    fn rational_sites_match_the_dense_tensor_on_every_stratum() {
        let q = |x: i64, y: i64| Q::new(x.into(), y.into());
        let mut seed = 0x7ab5_8ca2_u32;
        let mut sample = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            (seed >> 8) as i64
        };
        for trial in 0..50 {
            let corners: [[Q; 4]; 8] = from_fn(|i| {
                from_fn(|a| {
                    let den = 1 + sample() % 13;
                    if a == 3 {
                        q(1 + sample() % 7, den)
                    } else if (trial + i + a) % 4 == 0 {
                        q(0, 1)
                    } else {
                        q(sample() % 101 - 50, den)
                    }
                })
            });
            let middle = from_fn::<_, 3, _>(|_| {
                let t = q(1 + sample() % 12, 13);
                if trial % 2 == 0 {
                    t
                } else {
                    -t
                }
            });
            for at in coordinates([3; 3]) {
                let t = from_fn::<_, 3, _>(|a| match at[a] {
                    0 => q(0, 1),
                    1 => middle[a].clone(),
                    _ => q(1, 1),
                });
                let mut expected = from_fn::<_, 4, _>(|_| q(0, 1));
                for (i, p) in corners.iter().enumerate() {
                    let mut coeff = q(1, 1);
                    for (a, u) in t.iter().enumerate() {
                        coeff *= if (i >> a) & 1 == 0 {
                            q(1, 1) - u
                        } else {
                            u.clone()
                        };
                    }
                    for (d, v) in expected.iter_mut().zip(p) {
                        *d += &coeff * v;
                    }
                }
                assert_eq!(trilinear(&corners, t.each_ref()), expected);
                if at[1] == 0 && at[2] == 0 {
                    assert_eq!(
                        super::super::vector::lerp(&corners[0], &corners[1], &t[0]),
                        expected
                    );
                }
            }
        }
    }
}
