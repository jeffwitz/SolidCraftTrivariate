//! Exact polar wedges between the planar rays of a straight terminal fan.
//!
//! The longitudinal width vanishes on one contact edge. This is a different
//! boundary singularity from the usual polar face, so the closed-domain
//! positive quotient certificate for a translation tile does not apply.
//! Qualification below proves the wedge form, its inverse in the interior,
//! and the exact nonnegative Bernstein Jacobian independently of provenance.

use crate::{
    bracket::BracketBlock,
    exact::{
        polynomial::divide_tensor_bernstein_boundary,
        rational_vectors_parallel,
        tensor_jacobian::homogeneous_jacobian_coefficients,
        vector::{cross3_q, dot3_q, encode_homogeneous_q},
    },
    spatial_certificate::CollapsedFaceDeclaration,
};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

type Point = [BigRational; 3];

/// A refusal of the explicit terminal-wedge construction or proof.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum TerminalTileRefusal {
    EmptyBlockIdentity,
    MalformedTile,
    NonPositiveWeight,
    NonPolarTensor,
    InvalidRadialRestriction,
    NonPlanarFace,
    IncompatibleLongitudinalDirections,
    DegenerateProjection,
    NotTerminalWedge,
    NonPositiveWidth,
    NonInjectiveProfile,
    NonPositiveOrientation,
    JacobianNotCertified,
    StorageOverflow,
}

/// Successful exact qualification of one wedge, recomputable from its net.
///
/// The map is injective and positively oriented in the open parameter cube.
/// Its singular sets are the optional `rho=0` face and the longitudinal
/// edge at `rho=1, theta=contact_theta_upper`. An exact radial restriction
/// can remove the polar face while retaining this contact edge. This is a
/// geometry certificate; analysis admissibility remains deferred.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct TerminalTileCertificate {
    pub polar_face: Option<CollapsedFaceDeclaration>,
    /// Radius at the lower parameter face, relative to the outer profile.
    pub radial_lower_bound: BigRational,
    pub contact_theta_upper: bool,
    /// Degrees after removing the polar-face factor, when that face exists.
    pub quotient_degrees: [usize; 3],
}

#[derive(Clone, Debug)]
pub(crate) struct TerminalTileConstruction {
    pub block: BracketBlock,
    /// The new tile's longitudinal side that matches the adjacent tile.
    pub shared_upper: bool,
    pub certificate: TerminalTileCertificate,
}

/// Continue a polar tile across one planar fan sector, without changing its
/// shared profile. Projection and common homogeneous encoding are exact.
///
/// `adjacent_upper` selects the adjacent block's `s=0/1` face. The three
/// homogeneous target points define the next fan plane. Projection is along
/// the physical straight edge; the result chooses its own longitudinal
/// orientation, reported by `shared_upper`.
pub(crate) fn build_terminal_tile(
    id: String,
    adjacent_tile: &BracketBlock,
    adjacent_upper: bool,
    edge_direction: [i128; 3],
    target_plane: [[i64; 4]; 3],
) -> Result<TerminalTileConstruction, TerminalTileRefusal> {
    if id.is_empty() {
        return Err(TerminalTileRefusal::EmptyBlockIdentity);
    }
    let theta_degree = checked_degree(adjacent_tile)?;
    let direction = edge_direction.map(|value| BigRational::from_integer(BigInt::from(value)));
    let origin = point(target_plane[0])?;
    let normal = cross3_q(
        &subtract(&point(target_plane[1])?, &origin),
        &subtract(&point(target_plane[2])?, &origin),
    );
    let denominator = dot3_q(&normal, &direction);
    if denominator.is_zero() {
        return Err(TerminalTileRefusal::DegenerateProjection);
    }
    let offset = dot3_q(&normal, &origin);
    let mut homogeneous = Vec::with_capacity(adjacent_tile.controls.len());
    for rho in 0..=1 {
        for theta in 0..=theta_degree {
            let source = adjacent_tile.controls
                [flat(rho, theta, usize::from(adjacent_upper), theta_degree)]
            .map(|value| BigRational::from_integer(value.into()));
            let numerator = &offset * &source[3]
                - dot3_q(&normal, &std::array::from_fn(|axis| source[axis].clone()));
            let distance = numerator / &denominator;
            let projected = std::array::from_fn(|axis| {
                if axis == 3 {
                    source[3].clone()
                } else {
                    &source[axis] + &direction[axis] * &distance
                }
            });
            homogeneous.push(source);
            homogeneous.push(projected);
        }
    }
    let mut block = BracketBlock {
        id,
        degrees: adjacent_tile.degrees,
        controls: encode_homogeneous_q(&homogeneous)
            .map_err(|_| TerminalTileRefusal::StorageOverflow)?,
    };
    let orientation = longitudinal_orientation(&block)?;
    if orientation.is_zero() {
        return Err(TerminalTileRefusal::DegenerateProjection);
    }
    let shared_upper = orientation.is_negative();
    if shared_upper {
        reverse_longitudinal(&mut block);
    }
    let certificate = qualify_terminal_tile(&block)?;
    Ok(TerminalTileConstruction {
        block,
        shared_upper,
        certificate,
    })
}

/// Reconstruct the complete proof from a stored net; no constructor flag or
/// block name is trusted. The admitted class is degree `(1, 1|2, 1)` with
/// separable positive theta weights, planar longitudinal faces, and parallel
/// longitudinal fibres whose width only vanishes at one profile endpoint.
/// Exact radial restrictions `[a,1]`, with `0 <= a < 1`, are reconstructed
/// coefficientwise, including children with no collapsed parameter face.
pub(crate) fn qualify_terminal_tile(
    block: &BracketBlock,
) -> Result<TerminalTileCertificate, TerminalTileRefusal> {
    let degree = checked_degree(block)?;
    let points = block
        .controls
        .iter()
        .copied()
        .map(point)
        .collect::<Result<Vec<_>, _>>()?;
    for rho in 0..=1 {
        for theta in 0..=degree {
            for s in 0..=1 {
                if block.controls[flat(rho, theta, s, degree)][3]
                    != block.controls[flat(0, theta, 0, degree)][3]
                {
                    return Err(TerminalTileRefusal::NonPolarTensor);
                }
            }
        }
    }
    let (radial_lower_bound, centers) = recover_radial_frame(&points, degree)?;
    let direction = subtract(&centers[1], &centers[0]);
    let contact_theta_upper = qualify_width(&points, degree, &direction)?;
    qualify_profile(&points, degree, &centers, &direction)?;
    let (degrees, coefficients) = homogeneous_jacobian_coefficients(block.degrees, &block.controls)
        .map_err(|_| TerminalTileRefusal::JacobianNotCertified)?;
    let polar_face = radial_lower_bound
        .is_zero()
        .then_some(CollapsedFaceDeclaration {
            face_axis: 0,
            upper: false,
            collapse_axis: 1,
        });
    let (quotient_degrees, quotient) = if polar_face.is_some() {
        divide_tensor_bernstein_boundary(degrees, &coefficients, 0, false)
            .map_err(|_| TerminalTileRefusal::JacobianNotCertified)?
    } else {
        (degrees, coefficients)
    };
    if quotient.iter().any(Signed::is_negative) || !quotient.iter().any(Signed::is_positive) {
        return Err(TerminalTileRefusal::JacobianNotCertified);
    }
    Ok(TerminalTileCertificate {
        polar_face,
        radial_lower_bound,
        contact_theta_upper,
        quotient_degrees,
    })
}

/// Recover `P0(theta,s) = C_s + a (P1(theta,s) - C_s)` exactly. Equal
/// theta weights on both radial rows make this a rational-map identity,
/// not merely a relation between corner samples. A single `a` must hold
/// for both longitudinal faces and every profile control.
fn recover_radial_frame(
    points: &[Point],
    degree: usize,
) -> Result<(BigRational, [Point; 2]), TerminalTileRefusal> {
    let at = |rho, theta, s| &points[flat(rho, theta, s, degree)];
    let inner = subtract(at(0, degree, 0), at(0, 0, 0));
    let outer = subtract(at(1, degree, 0), at(1, 0, 0));
    let pivot = outer
        .iter()
        .position(|value| !value.is_zero())
        .ok_or(TerminalTileRefusal::NonInjectiveProfile)?;
    let lower = &inner[pivot] / &outer[pivot];
    if lower.is_negative() || lower >= BigRational::one() {
        return Err(TerminalTileRefusal::InvalidRadialRestriction);
    }
    let radial_span = BigRational::one() - &lower;
    let centers: [Point; 2] = std::array::from_fn(|s| {
        std::array::from_fn(|axis| {
            (&at(0, 0, s)[axis] - &lower * &at(1, 0, s)[axis]) / &radial_span
        })
    });
    for (s, center) in centers.iter().enumerate() {
        for theta in 0..=degree {
            let expected: Point = std::array::from_fn(|axis| {
                &center[axis] + &lower * (&at(1, theta, s)[axis] - &center[axis])
            });
            if &expected != at(0, theta, s) {
                return Err(TerminalTileRefusal::NonPolarTensor);
            }
        }
    }
    Ok((lower, centers))
}

/// Every longitudinal difference is a scalar multiple of the center rail.
/// Nonnegative coefficients give positive interior width. Positive width on
/// rho=0 and at the opposite profile endpoint restricts its zeros exactly to
/// the declared contact edge, including the rest of the closed cube boundary.
fn qualify_width(
    points: &[Point],
    degree: usize,
    direction: &Point,
) -> Result<bool, TerminalTileRefusal> {
    let axis = direction
        .iter()
        .position(|value| !value.is_zero())
        .ok_or(TerminalTileRefusal::NotTerminalWedge)?;
    let mut widths = Vec::with_capacity(2 * (degree + 1));
    for rho in 0..=1 {
        for theta in 0..=degree {
            let difference = subtract(
                &points[flat(rho, theta, 1, degree)],
                &points[flat(rho, theta, 0, degree)],
            );
            if !rational_vectors_parallel(&difference, direction) {
                return Err(TerminalTileRefusal::IncompatibleLongitudinalDirections);
            }
            let width = &difference[axis] / &direction[axis];
            if width.is_negative() {
                return Err(TerminalTileRefusal::NonPositiveWidth);
            }
            widths.push(width);
        }
    }
    let first_zero = widths[degree + 1].is_zero();
    let last_zero = widths[2 * degree + 1].is_zero();
    match (first_zero, last_zero) {
        (true, false) => Ok(false),
        (false, true) => Ok(true),
        _ => Err(TerminalTileRefusal::NotTerminalWedge),
    }
}

/// Projection along E onto s=0 is one-to-one because that face's plane is
/// transverse to E. In that plane the outer control rays lie in the pointed
/// cone of their endpoints, with strictly ordered angles. Positive rational
/// weights preserve the cone, and the ordered cross products make the polar
/// angle strictly monotone. The radius is `a+(1-a)rho`, increasing strictly
/// for `0 <= a < 1`, so (rho,theta) is recoverable uniquely; positive width
/// then recovers s uniquely. This proves global injection in the interior,
/// beyond the local Jacobian sign certificate.
fn qualify_profile(
    points: &[Point],
    degree: usize,
    centers: &[Point; 2],
    direction: &Point,
) -> Result<(), TerminalTileRefusal> {
    for (s, center) in centers.iter().enumerate() {
        let rays = (0..=degree)
            .map(|theta| subtract(&points[flat(1, theta, s, degree)], center))
            .collect::<Vec<_>>();
        let normal = cross3_q(&rays[0], &rays[degree]);
        if !dot3_q(&normal, direction).is_positive() {
            return Err(TerminalTileRefusal::NonPositiveOrientation);
        }
        if rays.iter().any(|ray| !dot3_q(&normal, ray).is_zero()) {
            return Err(TerminalTileRefusal::NonPlanarFace);
        }
        for pair in rays.windows(2) {
            if !dot3_q(&cross3_q(&pair[0], &pair[1]), direction).is_positive() {
                return Err(TerminalTileRefusal::NonInjectiveProfile);
            }
        }
    }
    Ok(())
}

fn longitudinal_orientation(block: &BracketBlock) -> Result<BigRational, TerminalTileRefusal> {
    let degree = checked_degree(block)?;
    let center = point(block.controls[flat(0, 0, 0, degree)])?;
    let last_center = point(block.controls[flat(0, 0, 1, degree)])?;
    let first = point(block.controls[flat(1, 0, 0, degree)])?;
    let last = point(block.controls[flat(1, degree, 0, degree)])?;
    Ok(dot3_q(
        &cross3_q(&subtract(&first, &center), &subtract(&last, &center)),
        &subtract(&last_center, &center),
    ))
}

fn checked_degree(block: &BracketBlock) -> Result<usize, TerminalTileRefusal> {
    let [rho, theta, longitudinal] = block.degrees;
    if rho != 1
        || longitudinal != 1
        || !matches!(theta, 1 | 2)
        || block.controls.len() != 4 * (theta + 1)
    {
        return Err(TerminalTileRefusal::MalformedTile);
    }
    if block.controls.iter().any(|control| control[3] <= 0) {
        return Err(TerminalTileRefusal::NonPositiveWeight);
    }
    Ok(theta)
}

fn point(control: [i64; 4]) -> Result<Point, TerminalTileRefusal> {
    if control[3] <= 0 {
        return Err(TerminalTileRefusal::NonPositiveWeight);
    }
    Ok(std::array::from_fn(|axis| {
        BigRational::new(control[axis].into(), control[3].into())
    }))
}

fn subtract(first: &Point, second: &Point) -> Point {
    std::array::from_fn(|axis| &first[axis] - &second[axis])
}

fn flat(rho: usize, theta: usize, s: usize, degree: usize) -> usize {
    (rho * (degree + 1) + theta) * 2 + s
}

fn reverse_longitudinal(block: &mut BracketBlock) {
    for pair in block.controls.chunks_exact_mut(2) {
        pair.swap(0, 1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::homogeneous_nets_equal;

    fn adjacent(degree: usize, slope: i64) -> BracketBlock {
        let mut controls = Vec::new();
        for rho in 0..=1 {
            for theta in 0..=degree {
                let weight = if degree == 2 && theta == degree { 2 } else { 1 };
                let (y, z) = if rho == 0 {
                    (1, 1)
                } else if theta == 0 {
                    (0, 1)
                } else if theta == degree {
                    (1, 2)
                } else {
                    (0, 2)
                };
                for x in [20, slope * y] {
                    controls.push([x * weight, y * weight, z * weight, weight]);
                }
            }
        }
        BracketBlock {
            id: "adjacent".into(),
            degrees: [1, degree, 1],
            controls,
        }
    }

    fn target() -> [[i64; 4]; 3] {
        [[0, 0, 0, 1], [0, 1, 0, 1], [0, 0, 1, 1]]
    }

    fn build(degree: usize, slope: i64) -> TerminalTileConstruction {
        build_terminal_tile(
            "wedge".into(),
            &adjacent(degree, slope),
            true,
            [1, 0, 0],
            target(),
        )
        .unwrap()
    }

    fn face(block: &BracketBlock, upper: bool) -> Vec<[i128; 4]> {
        block
            .controls
            .chunks_exact(2)
            .map(|pair| pair[usize::from(upper)].map(i128::from))
            .collect()
    }

    fn radial_child(block: &BracketBlock, lower: BigRational) -> BracketBlock {
        let degree = block.degrees[1];
        let mut controls = vec![std::array::from_fn(|_| BigRational::zero()); block.controls.len()];
        for theta in 0..=degree {
            for s in 0..=1 {
                let column = [0, 1].map(|rho| {
                    block.controls[flat(rho, theta, s, degree)]
                        .map(|value| BigRational::from_integer(value.into()))
                });
                let (_, child) = crate::exact::bezier::split(&column, &lower);
                for rho in 0..=1 {
                    controls[flat(rho, theta, s, degree)] = child[rho].clone();
                }
            }
        }
        BracketBlock {
            id: format!("{}-radial-child", block.id),
            degrees: block.degrees,
            controls: encode_homogeneous_q(&controls).unwrap(),
        }
    }

    #[test]
    fn preserves_the_shared_net_and_declares_both_boundary_singularities() {
        for degree in [1, 2] {
            for slope in [-3, 5] {
                let source = adjacent(degree, slope);
                let made = build(degree, slope);
                assert!(homogeneous_nets_equal(
                    &face(&source, true),
                    &face(&made.block, made.shared_upper)
                )
                .unwrap());
                for point in face(&made.block, !made.shared_upper) {
                    assert_eq!(point[0], 0);
                }
                assert_eq!(made.shared_upper, slope < 0);
                assert_eq!(
                    made.certificate.polar_face,
                    Some(CollapsedFaceDeclaration {
                        face_axis: 0,
                        upper: false,
                        collapse_axis: 1
                    })
                );
                assert!(made.certificate.radial_lower_bound.is_zero());
                assert!(!made.certificate.contact_theta_upper);
                assert_eq!(
                    qualify_terminal_tile(&made.block).unwrap(),
                    made.certificate
                );
            }
        }
    }

    #[test]
    fn exact_proof_survives_seeded_rigid_changes_scale_and_gauge() {
        let mut state = 0x6a09_e667_u64;
        for instance in 0..50 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let scale = 1 + (state % 7) as i64;
            let slope = (1 + ((state >> 8) % 13) as i64) * if state & 1 == 0 { 1 } else { -1 };
            let shift = [
                ((state >> 16) % 23) as i64 - 11,
                ((state >> 24) % 29) as i64 - 14,
                ((state >> 32) % 31) as i64 - 15,
            ];
            let degree = 1 + instance % 2;
            let cycle = instance % 3;
            let gauge = 1 + (instance % 5) as i64;
            let transform = |point: [i64; 4]| {
                let mut out = [0; 4];
                for axis in 0..3 {
                    out[axis] =
                        gauge * (scale * point[(axis + cycle) % 3] + shift[axis] * point[3]);
                }
                out[3] = point[3] * gauge;
                out
            };
            let mut source = adjacent(degree, slope);
            source.controls = source.controls.into_iter().map(transform).collect();
            let direction =
                std::array::from_fn(|axis| i128::from(usize::from((axis + cycle) % 3 == 0) as i64));
            let made = build_terminal_tile(
                format!("wedge-{instance}"),
                &source,
                true,
                direction,
                target().map(transform),
            )
            .unwrap();
            assert!(homogeneous_nets_equal(
                &face(&source, true),
                &face(&made.block, made.shared_upper)
            )
            .unwrap());
            assert_eq!(
                qualify_terminal_tile(&made.block).unwrap(),
                made.certificate
            );
        }
    }

    #[test]
    fn rejects_parallel_projection_and_planes_not_meeting_the_contact() {
        let source = adjacent(2, 3);
        assert_eq!(
            build_terminal_tile("wedge".into(), &source, true, [0, 1, 0], target()).unwrap_err(),
            TerminalTileRefusal::DegenerateProjection
        );
        let shifted = target().map(|mut point| {
            point[0] = -point[3];
            point
        });
        assert_eq!(
            build_terminal_tile("wedge".into(), &source, true, [1, 0, 0], shifted).unwrap_err(),
            TerminalTileRefusal::NotTerminalWedge
        );
    }

    #[test]
    fn stored_fold_or_missing_template_identity_is_not_qualified() {
        let made = build(2, 3);
        let mut reversed = made.block.clone();
        reverse_longitudinal(&mut reversed);
        assert_eq!(
            qualify_terminal_tile(&reversed),
            Err(TerminalTileRefusal::NonPositiveOrientation)
        );
        let mut folded = made.block.clone();
        for s in 0..=1 {
            folded.controls[flat(1, 1, s, 2)][2] = 0;
        }
        assert_eq!(
            qualify_terminal_tile(&folded),
            Err(TerminalTileRefusal::NonInjectiveProfile)
        );
        let mut broken_rail = made.block.clone();
        broken_rail.controls[flat(0, 1, 0, 2)][1] += 1;
        assert_eq!(
            qualify_terminal_tile(&broken_rail),
            Err(TerminalTileRefusal::NonPolarTensor)
        );
        let mut broken_fibre = made.block.clone();
        broken_fibre.controls[flat(1, 1, 0, 2)][1] += 1;
        assert!(qualify_terminal_tile(&broken_fibre).is_err());
    }

    #[test]
    fn qualifies_exact_radial_children_with_only_the_contact_edge_singular() {
        for degree in [1, 2] {
            for slope in [-3, 5] {
                let parent = build(degree, slope).block;
                for (numerator, denominator) in [(1, 10), (4, 5), (99, 100)] {
                    let lower = BigRational::new(numerator.into(), denominator.into());
                    let child = radial_child(&parent, lower.clone());
                    let certificate = qualify_terminal_tile(&child).unwrap();
                    assert_eq!(certificate.radial_lower_bound, lower);
                    assert_eq!(certificate.polar_face, None);
                    assert!(!certificate.contact_theta_upper);
                    assert!(crate::incidence::enumerate_faces(&[child])
                        .unwrap()
                        .collapsed
                        .is_empty());
                }
                let first = radial_child(&parent, BigRational::new(1.into(), 5.into()));
                let second = radial_child(&first, BigRational::new(3.into(), 4.into()));
                assert_eq!(
                    qualify_terminal_tile(&second).unwrap().radial_lower_bound,
                    BigRational::new(4.into(), 5.into())
                );
            }
        }
    }

    #[test]
    fn refuses_degenerate_or_inconsistent_radial_restrictions() {
        let parent = build(2, 3).block;
        for (numerator, denominator) in [(-1, 5), (1, 1), (6, 5)] {
            let child = radial_child(
                &parent,
                BigRational::new(numerator.into(), denominator.into()),
            );
            assert_eq!(
                qualify_terminal_tile(&child),
                Err(TerminalTileRefusal::InvalidRadialRestriction)
            );
        }
        let mut broken = radial_child(&parent, BigRational::new(4.into(), 5.into()));
        broken.controls[flat(0, 1, 0, 2)][2] += 1;
        assert_eq!(
            qualify_terminal_tile(&broken),
            Err(TerminalTileRefusal::NonPolarTensor)
        );
        let mut reversed = radial_child(&parent, BigRational::new(4.into(), 5.into()));
        reverse_longitudinal(&mut reversed);
        assert_eq!(
            qualify_terminal_tile(&reversed),
            Err(TerminalTileRefusal::NonPositiveOrientation)
        );
    }
}
