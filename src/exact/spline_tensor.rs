//! Tensor-line traversal; all geometric arithmetic remains in shared operators.

use super::{
    bezier::Q,
    spline::{Result, SplineError, MAX_CONTROLS},
};

pub(crate) fn index(shape: [usize; 3], at: [usize; 3]) -> usize {
    (at[0] * shape[1] + at[1]) * shape[2] + at[2]
}

pub(crate) fn coordinates(shape: [usize; 3]) -> impl Iterator<Item = [usize; 3]> {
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

pub(crate) fn map_axis<const N: usize>(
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
