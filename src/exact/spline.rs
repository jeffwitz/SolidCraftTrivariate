//! Exact univariate B-spline operations shared by curves and tensor parents.

use super::bezier::{self, Q};
use num_traits::{One, Zero};

pub const MAX_DEGREE: usize = 16;
pub const MAX_CONTROLS: usize = 65_536;
pub const MAX_EXTRACTED_CELLS: usize = 4_096;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SplineError {
    InvalidIdentity,
    InvalidAxis,
    InvalidDegree,
    InvalidShape,
    InvalidKnots,
    NotClamped,
    ExcessiveMultiplicity,
    InvalidTargetMultiplicity,
    NonPositiveWeight,
    OutsideDomain,
    DegreeReduction,
    KnotRemovalFailed,
    BudgetExceeded,
    CoefficientOverflow,
}

pub(crate) type Result<T> = std::result::Result<T, SplineError>;

pub(crate) fn validate_knots(p: usize, knots: &[Q], count: usize) -> Result<()> {
    validate_with_breaks(p, knots, count, false)
}

fn validate_with_breaks(p: usize, knots: &[Q], count: usize, allow_breaks: bool) -> Result<()> {
    validate_sequence(p, knots, count, allow_breaks, Ord::cmp)
}

/// Use numeric order for both storage and temporary exact knots. The derived
/// ordering on a stored Ratio is lexicographic and only suitable for map keys.
pub(crate) fn validate_sequence<T: Eq>(
    p: usize,
    knots: &[T],
    count: usize,
    allow_breaks: bool,
    compare: impl Fn(&T, &T) -> std::cmp::Ordering,
) -> Result<()> {
    if !(1..=MAX_DEGREE).contains(&p) {
        return Err(SplineError::InvalidDegree);
    }
    if count < p + 1 || count.checked_add(p + 1) != Some(knots.len()) {
        return Err(SplineError::InvalidShape);
    }
    if count > MAX_CONTROLS {
        return Err(SplineError::BudgetExceeded);
    }
    if knots.windows(2).any(|w| compare(&w[0], &w[1]).is_gt())
        || !compare(&knots[p], &knots[count]).is_lt()
    {
        return Err(SplineError::InvalidKnots);
    }
    if knots[..=p].iter().any(|u| u != &knots[p])
        || knots[count..].iter().any(|u| u != &knots[count])
    {
        return Err(SplineError::NotClamped);
    }
    // Sorted, so runs longer than the limit can be found with a
    // fixed look-ahead. Endpoint repetitions cannot be interior knots.
    let inside = &knots[p + 1..count];
    let limit = p + usize::from(allow_breaks);
    if inside.first() == Some(&knots[p])
        || inside.last() == Some(&knots[count])
        || inside.windows(limit + 1).any(|w| w[0] == w[limit])
    {
        return Err(SplineError::ExcessiveMultiplicity);
    }
    Ok(())
}

pub(crate) fn interior_knots(p: usize, knots: &[Q]) -> Vec<(Q, usize)> {
    let mut groups: Vec<(Q, usize)> = Vec::new();
    for u in &knots[p + 1..knots.len() - p - 1] {
        if let Some((last, multiplicity)) = groups.last_mut().filter(|(last, _)| last == u) {
            let _ = last;
            *multiplicity += 1;
        } else {
            groups.push((u.clone(), 1));
        }
    }
    groups
}

/// One Boehm insertion, over a common homogeneous gauge.
pub fn insert_once<const N: usize>(
    p: usize,
    knots: &[Q],
    controls: &[[Q; N]],
    u: &Q,
) -> Result<(Vec<Q>, Vec<[Q; N]>)> {
    // Curve intake already admits discontinuous knots. Insertion elsewhere
    // must preserve that contract; volume validation still requires C0.
    validate_with_breaks(p, knots, controls.len(), true)?;
    if controls.len() == MAX_CONTROLS {
        return Err(SplineError::BudgetExceeded);
    }
    if u <= &knots[p] || u >= &knots[controls.len()] {
        return Err(SplineError::OutsideDomain);
    }
    let multiplicity = knots.iter().filter(|k| *k == u).count();
    if multiplicity >= p {
        return Err(SplineError::ExcessiveMultiplicity);
    }
    let k = (p..controls.len())
        .find(|&i| knots[i] <= *u && *u < knots[i + 1])
        .ok_or(SplineError::OutsideDomain)?;
    let mut next = vec![std::array::from_fn(|_| Q::zero()); controls.len() + 1];
    next[..=k - p].clone_from_slice(&controls[..=k - p]);
    for i in k - p + 1..=k - multiplicity {
        let alpha = (u - &knots[i]) / (&knots[i + p] - &knots[i]);
        next[i] = std::array::from_fn(|c| {
            &alpha * &controls[i][c] + (Q::one() - &alpha) * &controls[i - 1][c]
        });
    }
    next[k - multiplicity + 1..].clone_from_slice(&controls[k - multiplicity..]);
    let mut next_knots = knots.to_vec();
    next_knots.insert(k + 1, u.clone());
    Ok((next_knots, next))
}

/// Invert one insertion, then verify every homogeneous coefficient by reinsertion.
pub(crate) fn remove_once<const N: usize>(
    p: usize,
    knots: &[Q],
    controls: &[[Q; N]],
    u: &Q,
) -> Result<(Vec<Q>, Vec<[Q; N]>)> {
    validate_knots(p, knots, controls.len())?;
    if u <= &knots[p] || u >= &knots[controls.len()] {
        return Err(SplineError::OutsideDomain);
    }
    let at = knots
        .iter()
        .position(|k| k == u)
        .ok_or(SplineError::KnotRemovalFailed)?;
    let mut reduced_knots = knots.to_vec();
    reduced_knots.remove(at);
    let count = controls.len() - 1;
    validate_knots(p, &reduced_knots, count)?;
    let multiplicity = reduced_knots.iter().filter(|k| *k == u).count();
    let k = (p..count)
        .find(|&i| reduced_knots[i] <= *u && *u < reduced_knots[i + 1])
        .ok_or(SplineError::KnotRemovalFailed)?;
    let mut reduced = controls[..count].to_vec();
    reduced[k - multiplicity..].clone_from_slice(&controls[k - multiplicity + 1..]);
    for i in k - p + 1..=k - multiplicity {
        let alpha = (u - &reduced_knots[i]) / (&reduced_knots[i + p] - &reduced_knots[i]);
        let point = std::array::from_fn(|c| {
            (&controls[i][c] - (Q::one() - &alpha) * &reduced[i - 1][c]) / &alpha
        });
        if i == k - multiplicity && point != reduced[i] {
            return Err(SplineError::KnotRemovalFailed);
        }
        reduced[i] = point;
    }
    let (check_knots, check) = insert_once(p, &reduced_knots, &reduced, u)?;
    if check_knots != knots || check != controls {
        return Err(SplineError::KnotRemovalFailed);
    }
    Ok((reduced_knots, reduced))
}

/// Preserve continuity: an old multiplicity m becomes m + target - p.
pub fn elevate<const N: usize>(
    p: usize,
    knots: &[Q],
    controls: &[[Q; N]],
    target: usize,
) -> Result<(Vec<Q>, Vec<[Q; N]>)> {
    validate_knots(p, knots, controls.len())?;
    if target < p {
        return Err(SplineError::DegreeReduction);
    }
    if target > MAX_DEGREE {
        return Err(SplineError::InvalidDegree);
    }
    if target == p {
        return Ok((knots.to_vec(), controls.to_vec()));
    }
    let original = interior_knots(p, knots);
    if (original.len() + 1) * target + 1 > MAX_CONTROLS {
        return Err(SplineError::BudgetExceeded);
    }
    let (mut refined_knots, mut refined) = (knots.to_vec(), controls.to_vec());
    for (u, multiplicity) in &original {
        for _ in *multiplicity..p {
            (refined_knots, refined) = insert_once(p, &refined_knots, &refined, u)?;
        }
    }
    let mut elevated = Vec::new();
    for span in 0..=original.len() {
        let cell = bezier::elevate(&refined[span * p..=span * p + p], target)
            .map_err(|_| SplineError::InvalidDegree)?;
        elevated.extend(cell.into_iter().skip(usize::from(span != 0)));
    }
    let mut elevated_knots = vec![knots[0].clone(); target + 1];
    for (u, _) in &original {
        elevated_knots.extend(vec![u.clone(); target]);
    }
    elevated_knots.extend(vec![knots.last().unwrap().clone(); target + 1]);
    for (u, multiplicity) in original {
        for _ in multiplicity + target - p..target {
            (elevated_knots, elevated) = remove_once(target, &elevated_knots, &elevated, &u)?;
        }
    }
    Ok((elevated_knots, elevated))
}

/// Basis values and global-parameter derivatives. Knot values use the right
/// limit, except the final domain endpoint, which uses the left limit.
pub fn basis(p: usize, knots: &[Q], u: &Q) -> Result<(Vec<Q>, Vec<Q>)> {
    let count = knots
        .len()
        .checked_sub(p + 1)
        .ok_or(SplineError::InvalidShape)?;
    validate_knots(p, knots, count)?;
    if u < &knots[p] || u > &knots[count] {
        return Err(SplineError::OutsideDomain);
    }
    let span = if u == &knots[count] {
        count - 1
    } else {
        (p..count)
            .find(|&i| knots[i] <= *u && *u < knots[i + 1])
            .ok_or(SplineError::OutsideDomain)?
    };
    let mut previous = vec![Q::zero(); knots.len() - 1];
    previous[span] = Q::one();
    let mut lower = Vec::new();
    for degree in 1..=p {
        if degree == p {
            lower = previous.clone();
        }
        let mut next = vec![Q::zero(); knots.len() - degree - 1];
        for i in 0..next.len() {
            if knots[i + degree] != knots[i] {
                next[i] += (u - &knots[i]) / (&knots[i + degree] - &knots[i]) * &previous[i];
            }
            if knots[i + degree + 1] != knots[i + 1] {
                next[i] += (&knots[i + degree + 1] - u) / (&knots[i + degree + 1] - &knots[i + 1])
                    * &previous[i + 1];
            }
        }
        previous = next;
    }
    let mut derivatives = vec![Q::zero(); count];
    let degree = Q::from_integer(p.into());
    for i in 0..count {
        if knots[i + p] != knots[i] {
            derivatives[i] += &degree * &lower[i] / (&knots[i + p] - &knots[i]);
        }
        if knots[i + p + 1] != knots[i + 1] {
            derivatives[i] -= &degree * &lower[i + 1] / (&knots[i + p + 1] - &knots[i + 1]);
        }
    }
    Ok((previous, derivatives))
}

/// Numerical extraction rows in Bernstein order for an interval inside
/// one nonempty span. The active controls start at `start`. The inputs
/// may have repeated knots. This is postprocessing, not exact geometry.
pub fn span_bernstein_f64(
    knots: &[f64],
    degree: usize,
    start: usize,
    [lo, hi]: [f64; 2],
) -> std::result::Result<Vec<Vec<f64>>, &'static str> {
    if degree > MAX_DEGREE {
        return Err("unsupported extraction degree");
    }
    let k = knots
        .get(start..)
        .and_then(|k| k.get(..2 * degree + 2))
        .ok_or("missing extraction knots")?;
    if k.iter().any(|t| !t.is_finite())
        || k.windows(2).any(|p| p[0] > p[1])
        || !(k[degree] <= lo && lo < hi && hi <= k[degree + 1])
    {
        return Err("empty or out-of-span Bernstein interval");
    }
    let mut rows = Vec::with_capacity(degree + 1);
    // Control j is the polar form at degree-j copies of lo and j of hi.
    // Apply the de Boor recursion to unit vectors. Every step interpolates
    // inside an interval containing [lo,hi], without a matrix inverse.
    for j in 0..=degree {
        let mut work = vec![vec![0.; degree + 1]; degree + 1];
        for (i, row) in work.iter_mut().enumerate() {
            row[i] = 1.;
        }
        for r in 1..=degree {
            let t = if r <= degree - j { lo } else { hi };
            for i in (r..=degree).rev() {
                let b = k[i + degree + 1 - r];
                let width = b - k[i];
                if !width.is_finite() || width <= 0. {
                    return Err("invalid extraction knot range");
                }
                let left = (b - t) / width;
                let right = (t - k[i]) / width;
                let (low, high) = work.split_at_mut(i);
                for (a, y) in low[i - 1].iter().zip(&mut high[0]) {
                    *y = left * a + right * *y;
                }
            }
        }
        rows.push(work.swap_remove(degree));
    }
    Ok(rows)
}

#[cfg(test)]
mod numerical_restriction {
    use super::*;
    use num_traits::ToPrimitive;

    #[test]
    fn clipped_and_bisected_span_matches_exact_basis_at_repeated_knots() {
        let q = |i: i32| Q::new(i.into(), 16.into());
        for p in 1..=8 {
            let count = p + 1;
            let mut k = vec![q(0); count];
            k.extend(vec![q(5); p]);
            k.push(q(12));
            k.extend(vec![q(16); count]);
            let times: Vec<_> = k.iter().map(|t| t.to_f64().unwrap()).collect();
            for (start, a, b) in [(0, 1, 5), (p, 5, 12), (p, 6, 10), (p + 1, 12, 16)] {
                let rows =
                    span_bernstein_f64(&times, p, start, [a as f64 / 16., b as f64 / 16.]).unwrap();
                for r in &rows {
                    assert!(r.iter().all(|v| *v >= 0.));
                    assert!((r.iter().sum::<f64>() - 1.).abs() < 4e-15);
                }
                let line = rows
                    .iter()
                    .map(|r| {
                        [r.iter()
                            .enumerate()
                            .map(|(i, x)| *x * (i + start).pow(2) as f64)
                            .sum::<f64>()]
                    })
                    .collect::<Vec<_>>();
                let (l, r) = bezier::bisect_tensor_f64([0, p, 0], &line, 1).unwrap();
                assert_eq!(l.last(), r.first());
                for (s, actual) in [(2 * a, l[0][0]), (a + b, r[0][0]), (2 * b, r[p][0])] {
                    let (v, _) = basis(p, &k, &Q::new(s.into(), 32.into())).unwrap();
                    let expected: Q = v
                        .iter()
                        .enumerate()
                        .map(|(i, u)| u * Q::from_integer(i.pow(2).into()))
                        .sum();
                    assert!((actual - expected.to_f64().unwrap()).abs() < 2e-12);
                }
            }
        }
        let k = [0., 0., 0., 0.5, 0.5, 1., 1., 1.];
        assert!(span_bernstein_f64(&k, 2, 1, [0.5, 0.5]).is_err());
        assert!(span_bernstein_f64(&k, 2, 0, [0., 0.75]).is_err());
        assert!(span_bernstein_f64(&k, 2, usize::MAX, [0., 0.5]).is_err());
        assert!(span_bernstein_f64(&k, 2, 0, [0., f64::NAN]).is_err());
        assert!(bezier::bisect_tensor_f64([1, 1, 0], &[[1.; 3]; 3], 1).is_err());
    }
}
