//! Rational normal-coordinate bands for curved extrusion-cap treatments.
//!
//! The curve parameter is retained exactly. Normal templates use a common
//! denominator. Residual strips may use a shared monotone radial substitution.
//! Global collar coverage is established by the caller from unchanged boundary
//! traces, closed seams and the certified orientation of every partition cell.

use crate::{
    bracket::BracketBlock,
    exact::{
        bezier::{evaluate_tensor, Q},
        polynomial::{
            add, bernstein_to_power, common_factor, degree, derivative, evaluate, exact_div, mul,
            power_to_bernstein, scale, sub, Polynomial,
        },
        vector::{cross3_q, dot3_q, encode_homogeneous_q},
    },
    local_edge_span_profile::{
        construct_local_edge_profile, LocalEdgeProfileRequest, MaterialOrientation, Point2,
        ProfileOperation, RationalLength, TangentSegment, Vector2,
    },
};
use num_traits::{Signed, Zero};

const MAX_RULED_DEGREE: usize = 12;
#[path = "ruled_residual.rs"]
pub(crate) mod residual;

#[path = "curved_offset.rs"]
mod offset;
pub(crate) use offset::{compact_offset_span, offset_span, unit_direction, NormalOffsetSpan};
#[path = "curved_certificate.rs"]
mod certificate;
pub(crate) use certificate::{certify_curved_piece, chart_orientation};
pub use certificate::{CurvedPieceCertificate, CurvedPieceKind};

pub(crate) type Curve = Vec<[Q; 4]>;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum CurvedBandRefusal {
    InvalidCurve,
    NonPlanarCurve,
    IrrationalAxialLength,
    DegenerateAxialDirection,
    DegenerateMaterialSide,
    NonPositiveDistance,
    UnsupportedDegree,
    NonPositiveWeight,
    DegenerateMap,
    ArithmeticOverflow,
    Offset(super::offset::OffsetRefusal),
    Approximation(super::offset_approx::ApproximationRefusal),
}

#[derive(Clone, Debug)]
pub(crate) struct CurvedPiece {
    pub block: BracketBlock,
    /// Only axis zero is reversed when choosing positive orientation.
    pub curve_reversed: bool,
}

struct CommonPair {
    first: Vec<[Q; 3]>,
    second: Vec<[Q; 3]>,
    weights: Vec<Q>,
}

/// Jacobian of the normal chart is `(q0(s)+a/size*q1(s))/size`.
/// Both numerators share the positive denominator below. The sign follows the
/// source parameter orientation and must be aligned with the audited collar.
pub(crate) struct NormalAreaDensity {
    pub constant_numerator: Polynomial,
    pub linear_numerator: Polynomial,
    pub denominator: Polynomial,
}

pub(crate) fn normal_area_density(
    source: &Curve,
    offset: &Curve,
    unit_inward: &[Q; 3],
) -> Result<NormalAreaDensity, CurvedBandRefusal> {
    let pair = common_pair(source, offset)?;
    let c: [Polynomial; 3] = std::array::from_fn(|k| {
        bernstein_to_power(&pair.first.iter().map(|h| h[k].clone()).collect::<Vec<_>>())
    });
    let d: [Polynomial; 3] = std::array::from_fn(|k| {
        bernstein_to_power(
            &pair
                .second
                .iter()
                .zip(&pair.first)
                .map(|(o, c)| &o[k] - &c[k])
                .collect::<Vec<_>>(),
        )
    });
    let w = bernstein_to_power(&pair.weights);
    let dw = derivative(&w);
    let weighted_derivative = |x: &[Polynomial; 3]| -> [Polynomial; 3] {
        std::array::from_fn(|k| sub(&mul(&derivative(&x[k]), &w), &mul(&x[k], &dw)))
    };
    let determinant = |x: &[Polynomial; 3]| {
        (0..3).fold(vec![Q::zero()], |sum, k| {
            let j = (k + 1) % 3;
            let l = (k + 2) % 3;
            add(
                &sum,
                &scale(
                    &sub(&mul(&x[j], &d[l]), &mul(&x[l], &d[j])),
                    &unit_inward[k],
                ),
            )
        })
    };
    let mut components = [
        determinant(&weighted_derivative(&c)),
        determinant(&weighted_derivative(&d)),
        mul(&mul(&w, &w), &w),
    ];
    let factor = common_factor(&components).map_err(|_| CurvedBandRefusal::ArithmeticOverflow)?;
    for p in &mut components {
        *p = exact_div(p, &factor).ok_or(CurvedBandRefusal::ArithmeticOverflow)?;
    }
    if evaluate(&components[2], &Q::zero()).is_negative() {
        for value in components.iter_mut().flatten() {
            *value = -value.clone();
        }
    }
    let [constant_numerator, linear_numerator, denominator] = components;
    Ok(NormalAreaDensity {
        constant_numerator,
        linear_numerator,
        denominator,
    })
}

/// A ruled plane strip extruded by `inward`, over a fractional axial interval.
/// Parameters are `(curve, first-to-second, axial)`.
pub(crate) fn ruled_extrusion(
    id: String,
    first: &Curve,
    second: &Curve,
    inward: &[Q; 3],
    interval: [Q; 2],
) -> Result<CurvedPiece, CurvedBandRefusal> {
    if interval[0] >= interval[1] {
        return Err(CurvedBandRefusal::DegenerateMap);
    }
    let pair = common_pair(first, second)?;
    let p = pair.weights.len() - 1;
    let mut controls = Vec::with_capacity((p + 1) * 4);
    for i in 0..=p {
        for side in [&pair.first[i], &pair.second[i]] {
            for z in &interval {
                controls.push(std::array::from_fn(|axis| {
                    if axis == 3 {
                        pair.weights[i].clone()
                    } else {
                        &side[axis] + z * &inward[axis] * &pair.weights[i]
                    }
                }));
            }
        }
    }
    oriented_piece(id, [p, 1, 1], &controls)
}

/// Retained quarter-disc/triangle in the normal plane of a curved cap rim.
///
/// The map is `c(s)+a(rho,theta)*(o(s)-c(s))+size*b(rho,theta)*n`.
/// The dimensionless profile has endpoints `(0,1)` and `(1,0)`, and its polar
/// centre is `(1,1)`. It exactly covers the retained normal-template region.
/// Parameters are `(curve,rho,theta)`; rho=0 is the declared collapsed face,
/// rho=1 is the new treatment face, theta=0 joins the lower ring, and theta=1
/// joins the upper residual strip. The offset error is multiplied by a∈[0,1].
pub(crate) fn normal_tile(
    id: String,
    source: &Curve,
    offset: &Curve,
    inward_unit: &[Q; 3],
    size: &Q,
    fillet: bool,
) -> Result<CurvedPiece, CurvedBandRefusal> {
    if size <= &Q::zero() {
        return Err(CurvedBandRefusal::NonPositiveDistance);
    }
    let pair = common_pair(source, offset)?;
    let profile = unit_profile(fillet)?;
    let p = pair.weights.len() - 1;
    let q = profile.len() - 1;
    let mut controls = Vec::with_capacity((p + 1) * 2 * (q + 1));
    for i in 0..=p {
        for rho in 0..=1 {
            for profile_control in &profile {
                let [a, b, weight] = profile_control;
                controls.push(std::array::from_fn(|axis| {
                    if axis == 3 {
                        &pair.weights[i] * weight
                    } else if rho == 0 {
                        (&pair.second[i][axis] + size * &inward_unit[axis] * &pair.weights[i])
                            * weight
                    } else {
                        &pair.first[i][axis] * weight
                            + (&pair.second[i][axis] - &pair.first[i][axis]) * a
                            + size * &inward_unit[axis] * &pair.weights[i] * b
                    }
                }));
            }
        }
    }
    oriented_piece(id, [p, 1, q], &controls)
}

fn unit_profile(fillet: bool) -> Result<Vec<[Q; 3]>, CurvedBandRefusal> {
    let length = RationalLength::new(1, 1);
    let rail = |name: &str, x, y| TangentSegment {
        name: name.into(),
        corner: Point2 { x: 0, y: 0 },
        direction: Vector2 { x, y },
        extent: None,
    };
    let profile = construct_local_edge_profile(&LocalEdgeProfileRequest {
        first: rail("wall", 0, 1),
        second: rail("cap", 1, 0),
        operation: if fillet {
            ProfileOperation::Fillet { radius: length }
        } else {
            ProfileOperation::Chamfer {
                distance_first: length,
                distance_second: length,
            }
        },
        material: MaterialOrientation::RightOfFirstRail,
    })
    .map_err(|_| CurvedBandRefusal::ArithmeticOverflow)?;
    let mut result: Vec<[Q; 3]> = profile
        .controls
        .into_iter()
        .map(|h| h.map(|v| Q::from_integer(v.into())))
        .collect();
    // The profile constructor may canonicalize its rail order. This map's
    // topology names theta=0 as the wall contact, independently of that order.
    if !result[0][0].is_zero() {
        result.reverse();
    }
    Ok(result)
}

fn powers(curve: &Curve) -> Result<[Polynomial; 4], CurvedBandRefusal> {
    if curve.len() < 2 || curve.iter().any(|h| h[3] <= Q::zero()) {
        return Err(CurvedBandRefusal::InvalidCurve);
    }
    Ok(std::array::from_fn(|axis| {
        bernstein_to_power(&curve.iter().map(|h| h[axis].clone()).collect::<Vec<_>>())
    }))
}

fn common_pair(first: &Curve, second: &Curve) -> Result<CommonPair, CurvedBandRefusal> {
    let (a, b) = (powers(first)?, powers(second)?);
    let mut components: Vec<Polynomial> = (0..3)
        .map(|k| mul(&a[k], &b[3]))
        .chain((0..3).map(|k| mul(&b[k], &a[3])))
        .chain(std::iter::once(mul(&a[3], &b[3])))
        .collect();
    let factor = common_factor(&components).map_err(|_| CurvedBandRefusal::ArithmeticOverflow)?;
    for c in &mut components {
        *c = exact_div(c, &factor).ok_or(CurvedBandRefusal::ArithmeticOverflow)?;
    }
    if evaluate(&components[6], &Q::zero()).is_negative() {
        for value in components.iter_mut().flatten() {
            *value = -value.clone();
        }
    }
    let p = components.iter().map(degree).max().unwrap_or(0);
    // This is a representation budget, not a curve-family predicate.
    if p == 0 || p > MAX_RULED_DEGREE {
        return Err(CurvedBandRefusal::UnsupportedDegree);
    }
    let bernstein: Vec<Vec<Q>> = components
        .iter()
        .map(|c| power_to_bernstein(c, p).map_err(|_| CurvedBandRefusal::ArithmeticOverflow))
        .collect::<Result<_, _>>()?;
    if bernstein[6].iter().any(|w| w <= &Q::zero()) {
        return Err(CurvedBandRefusal::NonPositiveWeight);
    }
    Ok(CommonPair {
        first: (0..=p)
            .map(|i| std::array::from_fn(|k| bernstein[k][i].clone()))
            .collect(),
        second: (0..=p)
            .map(|i| std::array::from_fn(|k| bernstein[k + 3][i].clone()))
            .collect(),
        weights: bernstein[6].clone(),
    })
}

fn oriented_piece(
    id: String,
    degrees: [usize; 3],
    controls: &[[Q; 4]],
) -> Result<CurvedPiece, CurvedBandRefusal> {
    let mut block = BracketBlock {
        id,
        degrees,
        controls: encode_homogeneous_q(controls)
            .map_err(|_| CurvedBandRefusal::ArithmeticOverflow)?,
    };
    let middle = Q::new(1.into(), 2.into());
    let (value, derivatives) =
        evaluate_tensor(degrees, controls, &[middle.clone(), middle.clone(), middle])
            .map_err(|_| CurvedBandRefusal::ArithmeticOverflow)?;
    let jacobian: [[Q; 3]; 3] = std::array::from_fn(|j| {
        std::array::from_fn(|k| &derivatives[j][k] * &value[3] - &value[k] * &derivatives[j][3])
    });
    let sign = dot3_q(&cross3_q(&jacobian[0], &jacobian[1]), &jacobian[2]);
    if sign.is_zero() {
        return Err(CurvedBandRefusal::DegenerateMap);
    }
    let curve_reversed = sign.is_negative();
    if curve_reversed {
        let stride = (degrees[1] + 1) * (degrees[2] + 1);
        block.controls = block
            .controls
            .chunks_exact(stride)
            .rev()
            .flatten()
            .copied()
            .collect();
    }
    // This sign chooses orientation only. It is not a validity certificate;
    // the assembled partition must still pass whole-domain map certificates.
    Ok(CurvedPiece {
        block,
        curve_reversed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::bezier::{evaluate as evaluate_curve, multiply_linear};
    use num_traits::One;

    fn q(n: i64, d: i64) -> Q {
        Q::new(n.into(), d.into())
    }
    fn circle(radius: i64) -> Curve {
        [
            [radius, 0, 0, 1],
            [radius, radius, 0, 1],
            [0, 2 * radius, 0, 2],
        ]
        .into_iter()
        .map(|h| h.map(|v| q(v, 1)))
        .collect()
    }
    fn position(c: &[Q; 4]) -> [Q; 3] {
        std::array::from_fn(|k| &c[k] / &c[3])
    }
    fn net(block: &BracketBlock) -> Curve {
        block.controls.iter().map(|h| h.map(|v| q(v, 1))).collect()
    }

    #[test]
    fn circular_normal_templates_have_exact_geometry_and_recomputed_proofs() {
        let c = circle(5);
        let d = circle(7);
        let e = [q(0, 1), q(0, 1), q(12, 1)];
        let n = unit_direction(&e).unwrap().0;
        let size = q(1, 4);
        let offset = offset_span(&c, &d, &e, &size, &q(1, 1000))
            .unwrap()
            .remove(0);
        assert_eq!(offset.error_bound, Q::zero());
        let strip =
            ruled_extrusion("ring".into(), &c, &offset.offset, &e, [Q::zero(), Q::one()]).unwrap();
        assert_eq!(
            certify_curved_piece(&strip.block).unwrap().kind,
            CurvedPieceKind::RuledStrip
        );
        for fillet in [false, true] {
            let tile = normal_tile("tile".into(), &c, &offset.offset, &n, &size, fillet).unwrap();
            assert!(certify_curved_piece(&tile.block).is_some());
            for interval in [[q(0, 1), q(3, 4)], [q(1, 4), q(1, 1)], [q(1, 4), q(3, 4)]] {
                let descendant = certificate::radial_restriction(&tile.block, &interval).unwrap();
                let proof = certify_curved_piece(&descendant).unwrap();
                assert_eq!(proof.radial_lower_bound, Some(&interval[0] / &interval[1]));
                assert_eq!(proof.collapsed_face.is_some(), interval[0].is_zero());
                let mut altered = descendant.clone();
                altered.controls[4][0] += altered.controls[4][3];
                assert!(certify_curved_piece(&altered).is_none());
            }
            for s in [q(0, 1), q(1, 3), q(1, 1)] {
                let source_s = if tile.curve_reversed {
                    Q::one() - &s
                } else {
                    s.clone()
                };
                let radial = position(&evaluate_curve(&c, &source_s)).map(|v| v / q(5, 1));
                for t in [q(0, 1), q(2, 5), q(1, 1)] {
                    let p = position(
                        &evaluate_tensor(
                            tile.block.degrees,
                            &net(&tile.block),
                            &[s.clone(), Q::one(), t],
                        )
                        .unwrap()
                        .0,
                    );
                    let a = dot3_q(&p, &radial) - q(5, 1);
                    if fillet {
                        assert_eq!(
                            (&a - &size) * (&a - &size) + (&p[2] - &size) * (&p[2] - &size),
                            &size * &size
                        );
                    } else {
                        assert_eq!(a + &p[2], size);
                    }
                }
            }
            let mut corrupted = tile.block.clone();
            corrupted.controls[4][0] += corrupted.controls[4][3];
            assert!(certify_curved_piece(&corrupted).is_none());
        }
        let density = normal_area_density(&c, &offset.offset, &n).unwrap();
        assert!(crate::exact::polynomial::is_zero(&sub(
            &scale(&density.linear_numerator, &q(5, 1)),
            &scale(&density.constant_numerator, &size),
        )));
    }

    #[test]
    fn noncircular_ph_curve_retains_parameter_and_certifies_degree_five_tiles() {
        let c: Curve = [[0, 0, 0, 1], [1, 0, 0, 1], [2, 1, 0, 1], [2, 3, 0, 1]]
            .into_iter()
            .map(|h| h.map(|v| q(v, 1)))
            .collect();
        let d = c
            .iter()
            .map(|h| [&h[0] - &h[3], &h[1] + &h[3], h[2].clone(), h[3].clone()])
            .collect();
        let e = [q(0, 1), q(0, 1), q(4, 1)];
        let n = unit_direction(&e).unwrap().0;
        let size = q(1, 4);
        let spans = offset_span(&c, &d, &e, &size, &q(1, 1000)).unwrap();
        assert_eq!(spans.len(), 1);
        let o = &spans[0];
        assert_eq!(o.error_bound, Q::zero());
        assert_eq!(o.offset.len(), 6);
        for t in [q(0, 1), q(1, 3), q(1, 1)] {
            let source = position(&evaluate_curve(&c, &t));
            let offset = position(&evaluate_curve(&o.offset, &t));
            let den = Q::one() + &t * &t;
            assert_eq!(&offset[0] - &source[0], -q(2, 1) * &t * &size / &den);
            assert_eq!(&offset[1] - &source[1], (Q::one() - &t * &t) * &size / &den);
        }
        for fillet in [false, true] {
            let tile = normal_tile("ph-tile".into(), &c, &o.offset, &n, &size, fillet).unwrap();
            assert_eq!(tile.block.degrees[0], 5);
            assert!(certify_curved_piece(&tile.block).is_some());
            let descendant =
                certificate::radial_restriction(&tile.block, &[q(1, 3), q(2, 3)]).unwrap();
            let proof = certify_curved_piece(&descendant).unwrap();
            assert_eq!(proof.radial_lower_bound, Some(q(1, 2)));
            assert!(proof.collapsed_face.is_none());
        }
        let source_gauged = multiply_linear(&c, &q(2, 1), &q(3, 1)).unwrap();
        let tile = normal_tile("gauge".into(), &source_gauged, &o.offset, &n, &size, true).unwrap();
        assert_eq!(tile.block.degrees[0], 5);
        assert!(certify_curved_piece(&tile.block).is_some());
    }

    #[test]
    fn independently_approximated_nurbs_spans_share_the_same_world_endpoint() {
        use crate::exact::bezier::{projectively_equal, restrict};
        let c: Curve = [[5, 0, 0, 1], [5, 3, 0, 1], [0, 6, 0, 2]]
            .into_iter()
            .map(|h| h.map(|v| q(v, 1)))
            .collect();
        let d: Curve = c
            .iter()
            .map(|h| [&h[0] * q(2, 1), &h[1] * q(2, 1), h[2].clone(), h[3].clone()])
            .collect();
        let e = [q(0, 1), q(0, 1), q(12, 1)];
        let mut pieces = Vec::new();
        for interval in [[q(0, 1), q(1, 4)], [q(1, 4), q(1, 1)]] {
            let source = restrict(&c, &interval[0], &interval[1]).unwrap();
            let back = restrict(&d, &interval[0], &interval[1]).unwrap();
            let spans = offset_span(&source, &back, &e, &q(1, 4), &q(1, 1000)).unwrap();
            assert!(spans.len() > 1);
            assert!(spans.iter().all(|span| span.error_bound > Q::zero()));
            pieces.push(spans);
        }
        let left = pieces[0].last().unwrap().offset.last().unwrap();
        let right = &pieces[1][0].offset[0];
        assert!(projectively_equal(left, right));
        // Previously the local origins at this non-grid point made both
        // world coordinates differ by exactly 1/3_400_000 mm.
        assert_eq!(position(left), position(right));
    }
}
