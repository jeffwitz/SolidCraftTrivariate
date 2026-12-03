//! Exact sign classification for a rational Bezier volume map.
//!
//! Unlike `spatial_certificate`, this certificate accepts zeros confined to
//! parameter-boundary strata. It proves the Jacobian sign on the open cube
//! from exact Bernstein coefficients and records the complete boundary zero
//! set represented by those coefficients. It does not prove global
//! injectivity or material coverage.

#[path = "geometric_orientation_subdivision.rs"]
mod subdivision;

use crate::exact::tensor_jacobian::{
    homogeneous_coordinate_derivative_numerator, homogeneous_jacobian_coefficients,
};
use num_rational::BigRational;
use num_traits::{Signed, Zero};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InteriorOrientation {
    Positive,
    Negative,
    Indeterminate,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct BoundarySide {
    pub axis: usize,
    pub upper: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SingularBoundaryStratum {
    /// Boundary constraints whose intersection is exactly a zero stratum.
    pub sides: Vec<BoundarySide>,
    /// Exact Bernstein vanishing order transverse to this stratum.
    pub order: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GeometricOrientationCertificate {
    pub orientation: InteriorOrientation,
    pub singular_boundary: Vec<SingularBoundaryStratum>,
    pub reason: Option<&'static str>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinateMonotonicityCertificate {
    pub coordinate: usize,
    pub parameter_axis: usize,
    pub increasing: bool,
    pub singular_boundary: Vec<SingularBoundaryStratum>,
}

/// Prove exact independence of one rational coordinate from a parameter.
/// The test is the polynomial identity `P_axis W - P W_axis == 0`.
pub fn certify_coordinate_independent(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    coordinate: usize,
    parameter_axis: usize,
) -> Result<bool, &'static str> {
    let (_, coefficients) =
        homogeneous_coordinate_derivative_numerator(degrees, controls, coordinate, parameter_axis)?;
    Ok(coefficients.iter().all(Zero::is_zero))
}

/// Prove a rational coordinate independent of each listed parameter axis.
pub fn coordinate_independence(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    coordinate: usize,
    parameter_axes: &[usize],
) -> Result<bool, &'static str> {
    for axis in parameter_axes {
        if !certify_coordinate_independent(degrees, controls, coordinate, *axis)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Prove strict monotonicity on the open cube from exact Bernstein signs of
/// `P_axis W - P W_axis`; boundary zero strata and their orders are retained.
pub fn certify_coordinate_monotonicity(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    coordinate: usize,
    parameter_axis: usize,
) -> Option<CoordinateMonotonicityCertificate> {
    let (derivative_degrees, coefficients) =
        homogeneous_coordinate_derivative_numerator(degrees, controls, coordinate, parameter_axis)
            .ok()?;
    let has_positive = coefficients.iter().any(|value| value.is_positive());
    let has_negative = coefficients.iter().any(|value| value.is_negative());
    let increasing = match (has_positive, has_negative) {
        (true, false) => true,
        (false, true) => false,
        _ => return None,
    };
    let singular_boundary = maximal_zero_strata(derivative_degrees, &coefficients)
        .into_iter()
        .map(|sides| SingularBoundaryStratum {
            order: vanishing_order(derivative_degrees, &coefficients, &sides),
            sides,
        })
        .collect();
    Some(CoordinateMonotonicityCertificate {
        coordinate,
        parameter_axis,
        increasing,
        singular_boundary,
    })
}

/// Classify Jacobian orientation on the open cube using exact stored
/// coefficients. Mixed initial hulls are subdivided exactly within the certificate budget.
pub fn certify_geometric_orientation(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
) -> GeometricOrientationCertificate {
    let indeterminate = |reason| GeometricOrientationCertificate {
        orientation: InteriorOrientation::Indeterminate,
        singular_boundary: Vec::new(),
        reason: Some(reason),
    };
    let Some(count) = degrees
        .iter()
        .try_fold(1usize, |count, degree| count.checked_mul(degree + 1))
    else {
        return indeterminate("control count overflow");
    };
    if controls.len() != count || controls.iter().any(|control| control[3] <= 0) {
        return indeterminate("invalid control net or nonpositive weight");
    }
    let (jacobian_degrees, coefficients) =
        match homogeneous_jacobian_coefficients(degrees, controls) {
            Ok(value) => value,
            Err(reason) => return indeterminate(reason),
        };
    let has_positive = coefficients.iter().any(|value| value.is_positive());
    let has_negative = coefficients.iter().any(|value| value.is_negative());
    let orientation = match (has_positive, has_negative) {
        (true, false) => InteriorOrientation::Positive,
        (false, true) => InteriorOrientation::Negative,
        (true, true) => match subdivision::orientation(jacobian_degrees, &coefficients) {
            Some(sign) => sign,
            None => return indeterminate("mixed exact Bernstein signs"),
        },
        (false, false) => {
            return GeometricOrientationCertificate {
                orientation: InteriorOrientation::Indeterminate,
                singular_boundary: Vec::new(),
                reason: Some("Jacobian numerator vanishes identically"),
            }
        }
    };
    let singular_boundary = maximal_zero_strata(jacobian_degrees, &coefficients)
        .into_iter()
        .map(|sides| SingularBoundaryStratum {
            order: vanishing_order(jacobian_degrees, &coefficients, &sides),
            sides,
        })
        .collect();
    GeometricOrientationCertificate {
        orientation,
        singular_boundary,
        reason: None,
    }
}

fn zero_boundary_strata(
    degrees: [usize; 3],
    coefficients: &[BigRational],
) -> Vec<Vec<BoundarySide>> {
    let mut result = Vec::new();
    for code in 1..27 {
        let mut value = code;
        let mut fixed = [None; 3];
        for axis in (0..3).rev() {
            let digit = value % 3;
            value /= 3;
            fixed[axis] = match digit {
                1 => Some(false),
                2 => Some(true),
                _ => None,
            };
        }
        let sides = fixed
            .iter()
            .enumerate()
            .filter_map(|(axis, upper)| upper.map(|upper| BoundarySide { axis, upper }))
            .collect::<Vec<_>>();
        let restricted = coefficients
            .iter()
            .enumerate()
            .all(|(flat_index, coefficient)| {
                let index = unflat(flat_index, degrees);
                let lies_on_stratum = fixed.iter().enumerate().all(|(axis, upper)| {
                    upper.is_none_or(|upper| index[axis] == if upper { degrees[axis] } else { 0 })
                });
                !lies_on_stratum || coefficient.is_zero()
            });
        if restricted {
            result.push(sides);
        }
    }
    result
}

fn maximal_zero_strata(
    degrees: [usize; 3],
    coefficients: &[BigRational],
) -> Vec<Vec<BoundarySide>> {
    let zero_strata = zero_boundary_strata(degrees, coefficients);
    zero_strata
        .iter()
        .filter(|candidate| {
            !zero_strata
                .iter()
                .any(|other| other.len() < candidate.len() && is_substratum(other, candidate))
        })
        .cloned()
        .collect()
}

fn unflat(value: usize, degrees: [usize; 3]) -> [usize; 3] {
    let width = degrees[2] + 1;
    let row = value / width;
    [
        row / (degrees[1] + 1),
        row % (degrees[1] + 1),
        value % width,
    ]
}

fn is_substratum(broad: &[BoundarySide], narrow: &[BoundarySide]) -> bool {
    broad
        .iter()
        .all(|side| narrow.iter().any(|candidate| candidate == side))
}

fn vanishing_order(
    degrees: [usize; 3],
    coefficients: &[BigRational],
    sides: &[BoundarySide],
) -> usize {
    coefficients
        .iter()
        .enumerate()
        .filter(|(_, coefficient)| !coefficient.is_zero())
        .map(|(flat_index, _)| {
            let index = unflat(flat_index, degrees);
            sides
                .iter()
                .map(|side| {
                    if side.upper {
                        degrees[side.axis] - index[side.axis]
                    } else {
                        index[side.axis]
                    }
                })
                .sum()
        })
        .min()
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn net(degrees: [usize; 3], mut point: impl FnMut([usize; 3]) -> [i64; 4]) -> Vec<[i64; 4]> {
        let mut controls = Vec::new();
        for i in 0..=degrees[0] {
            for j in 0..=degrees[1] {
                for k in 0..=degrees[2] {
                    controls.push(point([i, j, k]));
                }
            }
        }
        controls
    }

    #[test]
    fn classifies_exact_corner_and_face_zeros() {
        let corner = net([1, 1, 2], |[i, j, k]| {
            let t = [0, 1, 2][k];
            [
                4 * i as i64,
                4 * j as i64,
                2 * t * (i as i64 + j as i64) + [0, 0, 2][k],
                4,
            ]
        });
        let certificate = certify_geometric_orientation([1, 1, 2], &corner);
        assert_eq!(certificate.orientation, InteriorOrientation::Positive);
        assert_eq!(
            certificate.singular_boundary,
            vec![SingularBoundaryStratum {
                sides: vec![
                    BoundarySide {
                        axis: 0,
                        upper: false
                    },
                    BoundarySide {
                        axis: 1,
                        upper: false
                    },
                    BoundarySide {
                        axis: 2,
                        upper: false
                    },
                ],
                order: 1,
            }]
        );

        let face = net([2, 1, 1], |[i, j, k]| [[0, 0, 1][i], j as i64, k as i64, 1]);
        let certificate = certify_geometric_orientation([2, 1, 1], &face);
        assert_eq!(certificate.orientation, InteriorOrientation::Positive);
        assert_eq!(
            certificate.singular_boundary,
            vec![SingularBoundaryStratum {
                sides: vec![BoundarySide {
                    axis: 0,
                    upper: false
                }],
                order: 1,
            }]
        );
    }

    #[test]
    fn nonzero_restricted_coefficient_removes_face_zero() {
        let near_miss = net([2, 1, 1], |[i, j, k]| [[0, 1, 2][i], j as i64, k as i64, 1]);
        let certificate = certify_geometric_orientation([2, 1, 1], &near_miss);
        assert_eq!(certificate.orientation, InteriorOrientation::Positive);
        assert!(certificate.singular_boundary.is_empty());
    }

    #[test]
    fn classifies_positive_negative_and_mixed_interior_signs() {
        let positive = net([1, 1, 1], |[i, j, k]| [i as i64, j as i64, k as i64, 1]);
        assert_eq!(
            certify_geometric_orientation([1, 1, 1], &positive).orientation,
            InteriorOrientation::Positive
        );

        let negative = net([1, 1, 1], |[i, j, k]| [1 - i as i64, j as i64, k as i64, 1]);
        assert_eq!(
            certify_geometric_orientation([1, 1, 1], &negative).orientation,
            InteriorOrientation::Negative
        );

        let folded = net([2, 1, 1], |[i, j, k]| [[1, 0, 1][i], j as i64, k as i64, 1]);
        assert_eq!(
            certify_geometric_orientation([2, 1, 1], &folded).orientation,
            InteriorOrientation::Indeterminate
        );
    }
    #[test]
    fn subdivision_proves_strict_sign_and_keeps_only_original_boundary_zeros() {
        // F=(u,v,v*w*P(u)), P has quadratic Bernstein controls [1,-1/4,1].
        // P=1-5u(1-u)/2 >= 3/8, so the entire v=0 face is the only zero set.
        for sign in [1, -1] {
            let controls = net([2, 1, 1], |[i, j, k]| {
                [
                    2 * i as i64,
                    4 * j as i64,
                    sign * [4, -1, 4][i] * (j * k) as i64,
                    4,
                ]
            });
            let cert = certify_geometric_orientation([2, 1, 1], &controls);
            assert_eq!(
                cert.orientation,
                if sign == 1 {
                    InteriorOrientation::Positive
                } else {
                    InteriorOrientation::Negative
                }
            );
            assert_eq!(
                cert.singular_boundary,
                vec![SingularBoundaryStratum {
                    sides: vec![BoundarySide {
                        axis: 1,
                        upper: false
                    }],
                    order: 1
                }]
            );
        }
        // At -1 the split u=1/2 is singular; below -1 there is an interior fold.
        for middle in [-4, -8] {
            let controls = net([2, 1, 1], |[i, j, k]| {
                [2 * i as i64, 4 * j as i64, [4, middle, 4][i] * k as i64, 4]
            });
            assert_eq!(
                certify_geometric_orientation([2, 1, 1], &controls).orientation,
                InteriorOrientation::Indeterminate
            );
        }
    }
    #[test]
    fn exact_subdivision_certifies_the_generated_adjacent_chamfer_control_net() {
        let controls: [[i64; 4]; 42] = include!(
            "../tests/regressions/bernstein_orientation/adjacent_stock_chamfer_controls.json"
        );
        let (degrees, coefficients) =
            homogeneous_jacobian_coefficients([6, 1, 2], &controls).unwrap();
        assert!(coefficients.iter().any(Signed::is_positive));
        assert!(coefficients.iter().any(Signed::is_negative));
        let result = certify_geometric_orientation([6, 1, 2], &controls);
        assert_eq!(result.orientation, InteriorOrientation::Positive);
        assert_eq!(
            result.singular_boundary.len(),
            maximal_zero_strata(degrees, &coefficients).len()
        );
    }
}
