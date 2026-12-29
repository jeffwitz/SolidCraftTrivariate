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
