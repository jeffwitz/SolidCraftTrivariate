//! Straight translational polar tiles over exact local edge profiles.

use crate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    exact::{normalize_homogeneous, normalize_homogeneous_points},
    local_edge_span_profile::{LocalEdgeProfile, ProfileKind},
};

/// Failure while forming a checked integer representation of a polar tile.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PolarTileRefusal {
    EmptyBlockIdentity,
    MalformedProfile,
    NonPositiveWeight,
    ZeroProfileSweep,
    ZeroTranslationSweep,
    ArithmeticOverflow,
    StorageOverflow,
}

/// Build a tensor block in `(rho, theta, s)` order by translating one exact
/// conic or segment profile along the z interval.
///
/// `axis_center` is an exact homogeneous planar point `[x*w, y*w, w]`.
/// The `rho=0` row is copied at every profile control with the same positive
/// theta weights, so it represents one axis line collapsed along `theta`.
/// The `rho=1` row is the supplied profile, up to one common homogeneous
/// gauge for the entire stored tensor net.
pub fn build_translation_tile(
    id: String,
    profile: &LocalEdgeProfile,
    axis_center: [i128; 3],
    z_interval: [i64; 2],
) -> Result<BracketBlock, PolarTileRefusal> {
    if id.is_empty() {
        return Err(PolarTileRefusal::EmptyBlockIdentity);
    }
    if z_interval[0] == z_interval[1] {
        return Err(PolarTileRefusal::ZeroTranslationSweep);
    }
    let expected_controls = match profile.kind {
        ProfileKind::FilletConic => 3,
        ProfileKind::ChamferSegment => 2,
    };
    if profile.controls.len() != expected_controls {
        return Err(PolarTileRefusal::MalformedProfile);
    }
    if profile.controls.iter().any(|control| control[2] <= 0) || axis_center[2] <= 0 {
        return Err(PolarTileRefusal::NonPositiveWeight);
    }

    let endpoints = normalize_homogeneous_points(&[
        profile.controls[0],
        profile.controls[profile.controls.len() - 1],
    ])
    .map_err(|_| PolarTileRefusal::MalformedProfile)?;
    if endpoints[0] == endpoints[1] {
        return Err(PolarTileRefusal::ZeroProfileSweep);
    }

    let center = normalize_homogeneous(std::slice::from_ref(&axis_center))
        .map_err(|_| PolarTileRefusal::ArithmeticOverflow)?[0];
    let normalized_profile = normalize_homogeneous(&profile.controls)
        .map_err(|_| PolarTileRefusal::ArithmeticOverflow)?;
    let theta_degree = normalized_profile.len() - 1;
    let theta_sign = profile_sweep_sign(center, &normalized_profile)?;
    let z_sign = (i128::from(z_interval[1]) - i128::from(z_interval[0])).signum();
    let reverse_theta = theta_sign * z_sign < 0;
    let mut homogeneous = Vec::with_capacity((2 * (theta_degree + 1)) * 2);

    for rho in 0..=1 {
        for theta in 0..=theta_degree {
            let source_theta = if reverse_theta {
                theta_degree - theta
            } else {
                theta
            };
            let profile_control = normalized_profile[source_theta];
            let profile_weight = profile_control[2];
            for z in z_interval {
                let weight = center[2]
                    .checked_mul(profile_weight)
                    .ok_or(PolarTileRefusal::ArithmeticOverflow)?;
                let point = if rho == 0 {
                    [
                        center[0]
                            .checked_mul(profile_weight)
                            .ok_or(PolarTileRefusal::ArithmeticOverflow)?,
                        center[1]
                            .checked_mul(profile_weight)
                            .ok_or(PolarTileRefusal::ArithmeticOverflow)?,
                        i128::from(z)
                            .checked_mul(weight)
                            .ok_or(PolarTileRefusal::ArithmeticOverflow)?,
                        weight,
                    ]
                } else {
                    [
                        profile_control[0]
                            .checked_mul(center[2])
                            .ok_or(PolarTileRefusal::ArithmeticOverflow)?,
                        profile_control[1]
                            .checked_mul(center[2])
                            .ok_or(PolarTileRefusal::ArithmeticOverflow)?,
                        i128::from(z)
                            .checked_mul(weight)
                            .ok_or(PolarTileRefusal::ArithmeticOverflow)?,
                        weight,
                    ]
                };
                if point[3] <= 0 {
                    return Err(PolarTileRefusal::NonPositiveWeight);
                }
                homogeneous.push(point);
            }
        }
    }

    let homogeneous =
        normalize_homogeneous(&homogeneous).map_err(|_| PolarTileRefusal::ArithmeticOverflow)?;
    let controls = homogeneous
        .into_iter()
        .map(|control| {
            control
                .map(|value| i64::try_from(value).map_err(|_| PolarTileRefusal::StorageOverflow))
                .into_iter()
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| PolarTileRefusal::StorageOverflow)
        })
        .collect::<Result<Vec<[i64; 4]>, PolarTileRefusal>>()?;

    Ok(BracketBlock {
        id,
        degrees: [1, theta_degree, 1],
        controls,
    })
}

fn profile_sweep_sign(center: [i128; 3], controls: &[[i128; 3]]) -> Result<i128, PolarTileRefusal> {
    let point = |control: [i128; 3]| {
        Ok([
            Ratio::new(control[0], control[2]).map_err(|_| PolarTileRefusal::ArithmeticOverflow)?,
            Ratio::new(control[1], control[2]).map_err(|_| PolarTileRefusal::ArithmeticOverflow)?,
        ])
    };
    let center = point(center)?;
    let start = point(controls[0])?;
    let next = point(controls[1])?;
    let orientation = crate::sketch_quads::cross(center, start, next)
        .map_err(|_| PolarTileRefusal::ArithmeticOverflow)?
        .numerator()
        .signum();
    if orientation == 0 {
        return Err(PolarTileRefusal::ZeroProfileSweep);
    }
    Ok(orientation)
}

#[cfg(test)]
mod tests {
    use super::{build_translation_tile, PolarTileRefusal};
    use crate::{
        incidence::{enumerate_faces, CollapsedFaceImage},
        local_edge_span_profile::{
            construct_local_edge_profile, ApproximationBound, ContactRail, LocalEdgeProfile,
            LocalEdgeProfileRequest, MaterialOrientation, Point2, ProfileKind, ProfileOperation,
            RationalLength, TangentSegment, Vector2,
        },
        spatial_certificate::{
            certify_with_collapsed_face, AnalysisAdmissibility, CertificateBudget,
            CollapsedFaceDeclaration, CollapsedGeometryStatus, CollapsedMapRegularity,
        },
    };

    fn profile(kind: ProfileKind, controls: Vec<[i128; 3]>) -> LocalEdgeProfile {
        LocalEdgeProfile {
            kind,
            controls,
            approximation: ApproximationBound {
                upper_bound: RationalLength::new(0, 1),
                method: "test exact profile",
            },
            contact_rails: [
                ContactRail {
                    name: "rail-a".into(),
                    endpoint: [1, 0, 1],
                },
                ContactRail {
                    name: "rail-b".into(),
                    endpoint: [0, 1, 1],
                },
            ],
            material: MaterialOrientation::LeftOfFirstRail,
        }
    }

    fn rail(name: &str, x: i128, y: i128) -> TangentSegment {
        TangentSegment {
            name: name.into(),
            corner: Point2 { x: 0, y: 0 },
            direction: Vector2 { x, y },
            extent: None,
        }
    }

    fn exact_fillet() -> LocalEdgeProfile {
        construct_local_edge_profile(&LocalEdgeProfileRequest {
            first: rail("x", 1, 0),
            second: rail("y", 0, 1),
            operation: ProfileOperation::Fillet {
                radius: RationalLength::new(2, 1),
            },
            material: MaterialOrientation::LeftOfFirstRail,
        })
        .unwrap()
    }

    fn exact_chamfer() -> LocalEdgeProfile {
        construct_local_edge_profile(&LocalEdgeProfileRequest {
            first: rail("x", 1, 0),
            second: rail("y", 0, 1),
            operation: ProfileOperation::Chamfer {
                distance_first: RationalLength::new(2, 1),
                distance_second: RationalLength::new(2, 1),
            },
            material: MaterialOrientation::LeftOfFirstRail,
        })
        .unwrap()
    }

    fn certify_tile(block: &crate::bracket::BracketBlock) {
        let certificate = certify_with_collapsed_face(
            block.degrees,
            &block.controls,
            CollapsedFaceDeclaration {
                face_axis: 0,
                upper: false,
                collapse_axis: 1,
            },
            CertificateBudget::default(),
        );
        assert_eq!(
            certificate.geometric_validity,
            CollapsedGeometryStatus::LocalOrientationValid,
            "{certificate:?}"
        );
        assert_eq!(
            certificate.map_regularity,
            CollapsedMapRegularity::StrictAwayFromFace {
                face_axis: 0,
                upper: false,
                collapse_axis: 1,
                vanishing_order: 1,
            }
        );
        assert!(certificate.quotient_jacobian_lower_bound.unwrap() > 0.0);
        assert!(matches!(
            certificate.analysis_admissibility,
            AnalysisAdmissibility::Unresolved { .. }
        ));
    }

    fn at(block: &crate::bracket::BracketBlock, rho: usize, theta: usize, s: usize) -> [i64; 4] {
        let theta_count = block.degrees[1] + 1;
        block.controls[(rho * theta_count + theta) * 2 + s]
    }

    fn assert_profile_boundary(
        block: &crate::bracket::BracketBlock,
        profile: &LocalEdgeProfile,
        center_weight: i128,
        z_interval: [i64; 2],
        reversed_theta: bool,
    ) {
        let first_source = if reversed_theta {
            profile.controls.len() - 1
        } else {
            0
        };
        let factor =
            i128::from(at(block, 1, 0, 0)[3]) / (center_weight * profile.controls[first_source][2]);
        for theta in 0..profile.controls.len() {
            let source_theta = if reversed_theta {
                profile.controls.len() - 1 - theta
            } else {
                theta
            };
            let profile_control = profile.controls[source_theta];
            for s in 0..=1 {
                let control = at(block, 1, theta, s).map(i128::from);
                assert_eq!(control[0], profile_control[0] * center_weight * factor);
                assert_eq!(control[1], profile_control[1] * center_weight * factor);
                assert_eq!(control[3], profile_control[2] * center_weight * factor);
                assert_eq!(control[2], i128::from(z_interval[s]) * control[3]);
            }
        }
    }

    fn assert_quarter_circle_identity(profile: &LocalEdgeProfile) {
        assert_eq!(profile.controls.len(), 3);
        let power = |axis: usize| {
            let first = profile.controls[0][axis];
            let middle = profile.controls[1][axis];
            let last = profile.controls[2][axis];
            [first, 2 * (middle - first), first - 2 * middle + last]
        };
        let weights = power(2);
        let x_raw = power(0);
        let y_raw = power(1);
        let x: [i128; 3] = std::array::from_fn(|index| x_raw[index] - 2 * weights[index]);
        let y: [i128; 3] = std::array::from_fn(|index| y_raw[index] - 2 * weights[index]);
        let mut residual = [0_i128; 5];
        for i in 0..3 {
            for j in 0..3 {
                residual[i + j] += x[i] * x[j] + y[i] * y[j] - 4 * weights[i] * weights[j];
            }
        }
        assert_eq!(residual, [0; 5]);
    }

    #[test]
    fn fillet_tile_preserves_profile_coefficients_and_declares_axis_collapse() {
        let profile = exact_fillet();
        assert_eq!(profile.kind, ProfileKind::FilletConic);
        assert_eq!(profile.controls, vec![[2, 0, 1], [0, 0, 1], [0, 4, 2]]);
        let block =
            build_translation_tile("fillet-tile".into(), &profile, [2, 2, 1], [-3, 5]).unwrap();
        assert_eq!(block.degrees, [1, 2, 1]);
        assert_profile_boundary(&block, &profile, 1, [-3, 5], true);
        certify_tile(&block);
        let incidence = enumerate_faces(&[block]).unwrap();
        assert_eq!(incidence.collapsed.len(), 1);
        assert_eq!(incidence.collapsed[0].side.axis, 0);
        assert!(!incidence.collapsed[0].side.upper);
        assert!(matches!(
            &incidence.collapsed[0].image,
            CollapsedFaceImage::Curve { direction: 1, controls } if controls.len() == 2
        ));
        assert_eq!(incidence.exterior.len(), 5);
        assert!(incidence.interfaces.is_empty());

        // The exact profile lies on the circle centered at (2,2) with radius
        // two. Its positive-weight control hull is inside [0,2]^2, so the
        // section is exactly that circle's quarter arc; radial interpolation
        // from its center fills the quarter disk.
        assert_quarter_circle_identity(&profile);
    }

    #[test]
    fn chamfer_tile_has_two_theta_controls_and_the_same_collapsed_axis_contract() {
        let profile = exact_chamfer();
        let block =
            build_translation_tile("chamfer-tile".into(), &profile, [0, 0, 1], [1, 4]).unwrap();
        assert_eq!(block.degrees, [1, 1, 1]);
        assert_profile_boundary(&block, &profile, 1, [1, 4], false);
        certify_tile(&block);
        let incidence = enumerate_faces(&[block]).unwrap();
        assert_eq!(incidence.collapsed.len(), 1);
        assert_eq!(incidence.collapsed[0].side.axis, 0);
        assert!(matches!(
            &incidence.collapsed[0].image,
            CollapsedFaceImage::Curve { direction: 1, .. }
        ));
        // The linear profile joins (2,0) to (0,2); the axis is the original
        // corner (0,0), giving exactly the right triangle of area two.
        assert_eq!(profile.controls, vec![[2, 0, 1], [0, 2, 1]]);
        let signed_area2 = 2_i128 * 2 - 0 * 0;
        assert_eq!(signed_area2 / 2, 2);
    }

    #[test]
    fn reversed_translation_sweep_preserves_exact_endpoints_and_collapse() {
        let profile = exact_fillet();
        let block =
            build_translation_tile("reversed".into(), &profile, [2, 2, 1], [5, -3]).unwrap();
        assert_profile_boundary(&block, &profile, 1, [5, -3], false);
        assert_eq!(at(&block, 1, 0, 0)[2], 5 * at(&block, 1, 0, 0)[3]);
        assert_eq!(at(&block, 1, 0, 1)[2], -3 * at(&block, 1, 0, 1)[3]);
        certify_tile(&block);
        assert_eq!(enumerate_faces(&[block]).unwrap().collapsed.len(), 1);
    }

    #[test]
    fn rejects_malformed_weights_zero_sweep_and_storage_overflow() {
        assert_eq!(
            build_translation_tile(
                "bad".into(),
                &profile(ProfileKind::FilletConic, vec![[1, 0, 1]; 2]),
                [0, 0, 1],
                [0, 1]
            ),
            Err(PolarTileRefusal::MalformedProfile)
        );
        assert_eq!(
            build_translation_tile(
                "bad".into(),
                &profile(ProfileKind::ChamferSegment, vec![[1, 0, 0], [0, 1, 1]]),
                [0, 0, 1],
                [0, 1]
            ),
            Err(PolarTileRefusal::NonPositiveWeight)
        );
        assert_eq!(
            build_translation_tile(
                "bad".into(),
                &profile(ProfileKind::ChamferSegment, vec![[1, 0, 1], [2, 0, 2]]),
                [0, 0, 1],
                [0, 1]
            ),
            Err(PolarTileRefusal::ZeroProfileSweep)
        );
        assert_eq!(
            build_translation_tile("bad".into(), &exact_chamfer(), [0, 0, 1], [0, 0]),
            Err(PolarTileRefusal::ZeroTranslationSweep)
        );
        assert_eq!(
            build_translation_tile(
                "bad".into(),
                &profile(
                    ProfileKind::ChamferSegment,
                    vec![
                        [i128::from(i64::MAX) + 1, 0, 1],
                        [0, i128::from(i64::MAX) + 1, 1],
                    ],
                ),
                [0, 0, 1],
                [0, 1],
            ),
            Err(PolarTileRefusal::StorageOverflow)
        );
    }
}
