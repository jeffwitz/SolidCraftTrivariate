//! Exact recognition of rational Bezier curves that trace a straight segment.
//!
//! The curve's parameterization is deliberately discarded only after exact
//! recognition. The returned canonical controls describe the same physical
//! segment with an affine parameter and are intended for boundary topology.
//! They must not be used to replace or modify the source NURBS parent.
//!
//! For positive weights, the rational Bernstein basis is variation diminishing.
//! Thus nondecreasing scalar control coordinates along the endpoint direction
//! cannot trace a segment backward. The endpoint controls fix the closed
//! interval, and exact collinearity fixes the physical support. These
//! predicates prove that the canonical endpoint line has the same physical
//! locus, even though its parameterization differs.

use crate::boundary_shell::ShellControl;
use crate::exact::{bezier::Q, polynomial};
use num_traits::{One, Zero};

/// A certified physical segment and its affine degree-one representation.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct CanonicalStraightSegment<C = i64> {
    pub start: [Q; 3],
    pub end: [Q; 3],
    pub controls: [[C; 4]; 2],
}

impl<C> CanonicalStraightSegment<C> {
    /// Return the exact affine parameter of a point on the closed segment.
    pub fn parameter_of(&self, point: &[Q; 3]) -> Option<Q> {
        let direction: [Q; 3] = std::array::from_fn(|axis| &self.end[axis] - &self.start[axis]);
        let offset: [Q; 3] = std::array::from_fn(|axis| &point[axis] - &self.start[axis]);
        let length_squared: Q = direction.iter().map(|value| value * value).sum();
        if length_squared.is_zero() {
            return None;
        }
        let parameter = offset
            .iter()
            .zip(&direction)
            .map(|(point, direction)| point * direction)
            .sum::<Q>()
            / length_squared;
        let collinear = (0..3).all(|axis| offset[axis] == &parameter * &direction[axis]);
        (collinear && parameter >= Q::zero() && parameter <= Q::one()).then_some(parameter)
    }
}

/// Recognize a positive-weight rational Bezier curve that traverses one
/// straight segment monotonically, and encode that segment exactly as a
/// canonical degree-one homogeneous net.
///
/// `Ok(None)` means the controls are not exactly collinear. A degenerate or
/// backtracking collinear net, invalid weights, and canonical shell storage
/// overflow are errors.
pub(crate) fn canonical_straight_segment<C: ShellControl>(
    controls: &[[C; 4]],
) -> Result<Option<CanonicalStraightSegment<C>>, &'static str> {
    if controls.len() < 2 {
        return Err("straight curve requires at least two controls");
    }
    if controls.iter().any(|point| point[3] <= C::zero()) {
        return Err("straight curve controls require positive weights");
    }

    let points: Vec<[Q; 3]> = controls
        .iter()
        .map(|point| std::array::from_fn(|axis| Q::new(point[axis].into(), point[3].into())))
        .collect();
    let start = points[0].clone();
    let end = points[points.len() - 1].clone();
    let direction: [Q; 3] = std::array::from_fn(|axis| &end[axis] - &start[axis]);
    let collinear = points.iter().all(|point| {
        let offset: [Q; 3] = std::array::from_fn(|axis| &point[axis] - &start[axis]);
        collinear_with_direction(&offset, &direction)
    });
    if !collinear {
        return Ok(None);
    }

    let length_squared: Q = direction.iter().map(|value| value * value).sum();
    if length_squared.is_zero() {
        return Err("degenerate straight curve");
    }

    let mut previous = Q::zero();
    for point in &points {
        let offset: [Q; 3] = std::array::from_fn(|axis| &point[axis] - &start[axis]);
        let parameter = offset
            .iter()
            .zip(&direction)
            .map(|(point, direction)| point * direction)
            .sum::<Q>()
            / &length_squared;
        if parameter < Q::zero() || parameter > Q::one() || parameter < previous {
            if affine_trace(controls, &start, &direction) {
                break;
            }
            return Err("straight curve controls backtrack along the segment");
        }
        previous = parameter;
    }

    let homogeneous_endpoints = [
        [
            start[0].clone(),
            start[1].clone(),
            start[2].clone(),
            Q::one(),
        ],
        [end[0].clone(), end[1].clone(), end[2].clone(), Q::one()],
    ];
    let encoded = crate::exact::vector::encode_controls::<C>(&homogeneous_endpoints, [0; 3])
        .map_err(|e| e.message())?;
    let controls: [[C; 4]; 2] = encoded
        .try_into()
        .map_err(|_| "canonical straight segment has invalid control count")?;

    Ok(Some(CanonicalStraightSegment {
        start,
        end,
        controls,
    }))
}

// A positive polynomial gauge can reverse the order of the Euclidean
// controls of a perfectly affine line. After exact collinearity, a single
// varying coordinate suffices to prove X = (start + t * direction) W on
// the entire span. No cancellation, sampling or change of parent gauge.
fn affine_trace<C: ShellControl>(controls: &[[C; 4]], start: &[Q; 3], direction: &[Q; 3]) -> bool {
    let Some(axis) = direction.iter().position(|v| !v.is_zero()) else {
        return false;
    };
    let power = |k: usize| {
        let values = controls
            .iter()
            .map(|h| Q::from_integer(h[k].into()))
            .collect::<Vec<_>>();
        polynomial::bernstein_to_power(&values)
    };
    let line = vec![start[axis].clone(), direction[axis].clone()];
    power(axis) == polynomial::mul(&line, &power(3))
}

fn collinear_with_direction(offset: &[Q; 3], direction: &[Q; 3]) -> bool {
    (&offset[0] * &direction[1] == &offset[1] * &direction[0])
        && (&offset[0] * &direction[2] == &offset[2] * &direction[0])
        && (&offset[1] * &direction[2] == &offset[2] * &direction[1])
}

#[cfg(test)]
mod tests {
    use super::canonical_straight_segment;
    use crate::exact::bezier::Q;

    fn line(points: &[[i64; 3]], weights: &[i64]) -> Vec<[i64; 4]> {
        points
            .iter()
            .zip(weights)
            .map(|(point, weight)| {
                [
                    point[0] * weight,
                    point[1] * weight,
                    point[2] * weight,
                    *weight,
                ]
            })
            .collect()
    }

    fn endpoints(controls: &[[i64; 4]]) -> [[i64; 4]; 2] {
        canonical_straight_segment(controls)
            .unwrap()
            .unwrap()
            .controls
    }

    #[test]
    fn recognizes_affine_nonuniform_polynomial_and_rational_segments() {
        assert_eq!(
            endpoints(&line(&[[0, 0, 0], [1, 0, 0]], &[1, 1])),
            [[0, 0, 0, 1], [1, 0, 0, 1]]
        );
        assert_eq!(
            endpoints(&line(&[[0, 0, 0], [2, 0, 0], [3, 0, 0]], &[1, 1, 1])),
            [[0, 0, 0, 1], [3, 0, 0, 1]]
        );
        assert_eq!(
            endpoints(&line(&[[0, 0, 0], [1, 0, 0], [3, 0, 0]], &[1, 2, 3])),
            [[0, 0, 0, 1], [3, 0, 0, 1]]
        );
        assert_eq!(
            endpoints(&line(
                &[[0, 0, 0], [0, 0, 0], [1, 0, 0], [2, 0, 0], [2, 0, 0]],
                &[1, 2, 3, 2, 1],
            )),
            [[0, 0, 0, 1], [2, 0, 0, 1]]
        );
    }

    #[test]
    fn recognizes_oblique_and_reversed_segments() {
        let oblique = line(&[[2, -3, 5], [4, 1, 8], [8, 9, 14]], &[1, 1, 1]);
        assert_eq!(endpoints(&oblique), [[2, -3, 5, 1], [8, 9, 14, 1]]);
        let mut reversed = oblique;
        reversed.reverse();
        assert_eq!(endpoints(&reversed), [[8, 9, 14, 1], [2, -3, 5, 1]]);
    }

    #[test]
    fn canonical_result_is_independent_of_degree_and_homogeneous_gauge() {
        let cubic = line(
            &[[0, 0, 0], [2, 4, 6], [4, 8, 12], [6, 12, 18]],
            &[1, 1, 1, 1],
        );
        let scaled: Vec<_> = cubic
            .iter()
            .map(|point| point.map(|value| value * 7))
            .collect();
        assert_eq!(endpoints(&cubic), endpoints(&scaled));
        assert_eq!(endpoints(&cubic), [[0, 0, 0, 1], [6, 12, 18, 1]]);
        assert_eq!(
            endpoints(&line(&[[0, 0, 0], [6, 12, 18]], &[1, 1])),
            endpoints(&cubic)
        );
    }

    #[test]
    fn distinguishes_noncollinear_backtracking_and_degenerate_curves() {
        assert!(
            canonical_straight_segment(&line(&[[0, 0, 0], [1, 1, 0], [2, 0, 0]], &[1, 1, 1]))
                .unwrap()
                .is_none()
        );
        assert_eq!(
            canonical_straight_segment(&line(&[[0, 0, 0], [3, 0, 0], [2, 0, 0]], &[1, 1, 1]))
                .unwrap_err(),
            "straight curve controls backtrack along the segment"
        );
        assert_eq!(
            canonical_straight_segment(&line(&[[0, 0, 0], [1, 0, 0], [0, 0, 0]], &[1, 1, 1]))
                .unwrap_err(),
            "degenerate straight curve"
        );
    }

    #[test]
    fn rejects_nonpositive_weights_and_unrepresentable_canonical_gauge() {
        assert_eq!(
            canonical_straight_segment(&[[0, 0, 0, 1], [1, 0, 0, 0]]).unwrap_err(),
            "straight curve controls require positive weights"
        );
        assert_eq!(
            canonical_straight_segment(&[[0, 0, 0, 1], [1, 0, 0, -1]]).unwrap_err(),
            "straight curve controls require positive weights"
        );
        assert_eq!(
            canonical_straight_segment(&[[0, 0, 0, 1]]).unwrap_err(),
            "straight curve requires at least two controls"
        );
        let large = i64::MAX;
        let overflow = [[1, 0, 0, large], [1, 0, 0, large - 1]];
        assert_eq!(
            canonical_straight_segment(&overflow).unwrap_err(),
            "rational homogeneous net exceeds i64"
        );
    }

    #[test]
    fn segment_parameter_uses_exact_collinearity_and_closed_bounds() {
        let segment = canonical_straight_segment(&line(&[[2, -3, 5], [8, 9, 14]], &[1, 1]))
            .unwrap()
            .unwrap();
        assert_eq!(
            segment.parameter_of(&[
                Q::from_integer(5.into()),
                Q::from_integer(3.into()),
                Q::new(19.into(), 2.into()),
            ]),
            Some(Q::new(1.into(), 2.into()))
        );
        assert_eq!(
            segment.parameter_of(&[
                Q::from_integer(5.into()),
                Q::from_integer(3.into()),
                Q::from_integer(10.into()),
            ]),
            None
        );
        assert_eq!(
            segment.parameter_of(&[
                Q::from_integer(9.into()),
                Q::from_integer(11.into()),
                Q::from_integer(15.into()),
            ]),
            None
        );
    }
}
