//! Exact classification of rational boundary curves for native edge edits.
//!
//! The routines in this module are deliberately conservative. A numerical fit
//! or a set of samples can suggest a class, but admission requires identities
//! in the homogeneous control data. General offset construction is not admitted
//! here unless a continuous-domain certificate is available.

use crate::constraint_system::Ratio;
use crate::edge_ops::CurveType;

type LineData = ([Ratio; 3], [Ratio; 3]);
type CircleData = ([Ratio; 3], [Ratio; 3], Ratio);

/// One rational Bezier span in homogeneous world coordinates `(xw, yw, zw, w)`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RationalBezierSpan {
    pub degree: usize,
    pub controls: Vec<[i128; 4]>,
}

/// Exact geometric data established for a curve span.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CurveGeometry {
    Line {
        origin: [Ratio; 3],
        direction: [Ratio; 3],
    },
    CircularArc {
        center: [Ratio; 3],
        plane_normal: [Ratio; 3],
        radius_squared: Ratio,
    },
    GeneralRational,
}

/// Classification together with the frozen report enum used by the operator.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CurveClassification {
    pub curve_type: CurveType,
    pub geometry: CurveGeometry,
}

/// Rational vector field in Bernstein form, stored as three numerator nets
/// over one strictly positive scalar denominator net.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RationalVectorField {
    pub numerator_controls: Vec<[i128; 3]>,
    pub denominator_controls: Vec<i128>,
}

/// Exact frame-field classification. `Constant` means the vector field itself
/// is constant; it does not claim the vector has unit length.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FrameClassification {
    Constant([Ratio; 3]),
    Variable,
}

/// A conservative offset result for callers that need to report the reason
/// an approximation was not admitted.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OffsetCertification {
    Certified {
        bound_mm: crate::edge_ops::RationalMeasure,
        method: String,
        domain: String,
    },
    Refused {
        requested_bound_mm: crate::edge_ops::RationalMeasure,
        reason: &'static str,
    },
}

/// Errors mean the exact predicate could not be completed. They must not be
/// converted into a successful classification by a caller.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CurvePredicateError {
    InvalidControlNet,
    NonPositiveWeight,
    DegenerateCurve,
    ArithmeticOverflow,
}

/// Classify a rational Bezier span from exact homogeneous identities.
///
/// Lines are recognized at any degree. Circular arcs are currently recognized
/// for quadratic spans by a conic identity in the control net. Higher-degree
/// spans remain `GeneralRational` until an exact certificate for their curve
/// class is implemented.
pub fn classify_curve(
    span: &RationalBezierSpan,
) -> Result<CurveClassification, CurvePredicateError> {
    validate_span(span)?;
    if let Some(line) = line_data(&span.controls)? {
        return Ok(CurveClassification {
            curve_type: CurveType::Line,
            geometry: CurveGeometry::Line {
                origin: line.0,
                direction: line.1,
            },
        });
    }
    if span.degree == 2 {
        if let Some(circle) = circular_quadratic_data(span)? {
            return Ok(CurveClassification {
                curve_type: CurveType::CircularArc,
                geometry: CurveGeometry::CircularArc {
                    center: circle.0,
                    plane_normal: circle.1,
                    radius_squared: circle.2,
                },
            });
        }
    }
    Ok(CurveClassification {
        curve_type: CurveType::RationalSpline,
        geometry: CurveGeometry::GeneralRational,
    })
}

/// Return the exact curve type for reports without exposing construction data.
pub fn curve_type(span: &RationalBezierSpan) -> Result<CurveType, CurvePredicateError> {
    Ok(classify_curve(span)?.curve_type)
}

/// Classify a rational frame/vector field using a coefficient identity.
/// Sampling is never used to decide constancy.
pub fn classify_frame_field(
    field: &RationalVectorField,
) -> Result<FrameClassification, CurvePredicateError> {
    if field.numerator_controls.is_empty()
        || field.numerator_controls.len() != field.denominator_controls.len()
        || field.denominator_controls.iter().any(|weight| *weight <= 0)
    {
        return Err(CurvePredicateError::InvalidControlNet);
    }
    let first_weight = field.denominator_controls[0];
    let first = field.numerator_controls[0];
    let value = [
        ratio(first[0], first_weight)?,
        ratio(first[1], first_weight)?,
        ratio(first[2], first_weight)?,
    ];
    for (numerator, denominator) in field
        .numerator_controls
        .iter()
        .zip(&field.denominator_controls)
    {
        for axis in 0..3 {
            let lhs = numerator[axis]
                .checked_mul(first_weight)
                .ok_or(CurvePredicateError::ArithmeticOverflow)?;
            let rhs = first[axis]
                .checked_mul(*denominator)
                .ok_or(CurvePredicateError::ArithmeticOverflow)?;
            if lhs != rhs {
                return Ok(FrameClassification::Variable);
            }
        }
    }
    if value.iter().all(|component| component.numerator() == 0) {
        return Err(CurvePredicateError::DegenerateCurve);
    }
    Ok(FrameClassification::Constant(value))
}

fn validate_span(span: &RationalBezierSpan) -> Result<(), CurvePredicateError> {
    if span.controls.len()
        != span
            .degree
            .checked_add(1)
            .ok_or(CurvePredicateError::ArithmeticOverflow)?
        || span.controls.len() < 2
    {
        return Err(CurvePredicateError::InvalidControlNet);
    }
    if span.controls.iter().any(|control| control[3] <= 0) {
        return Err(CurvePredicateError::NonPositiveWeight);
    }
    Ok(())
}

fn ratio(numerator: i128, denominator: i128) -> Result<Ratio, CurvePredicateError> {
    Ratio::new(numerator, denominator).map_err(|_| CurvePredicateError::ArithmeticOverflow)
}

fn add(a: Ratio, b: Ratio) -> Result<Ratio, CurvePredicateError> {
    a.checked_add(b)
        .map_err(|_| CurvePredicateError::ArithmeticOverflow)
}

fn sub(a: Ratio, b: Ratio) -> Result<Ratio, CurvePredicateError> {
    a.checked_sub(b)
        .map_err(|_| CurvePredicateError::ArithmeticOverflow)
}

fn mul(a: Ratio, b: Ratio) -> Result<Ratio, CurvePredicateError> {
    a.checked_mul(b)
        .map_err(|_| CurvePredicateError::ArithmeticOverflow)
}

fn div(a: Ratio, b: Ratio) -> Result<Ratio, CurvePredicateError> {
    a.checked_div(b)
        .map_err(|_| CurvePredicateError::ArithmeticOverflow)
}

fn neg(value: Ratio) -> Result<Ratio, CurvePredicateError> {
    ratio(
        value
            .numerator()
            .checked_neg()
            .ok_or(CurvePredicateError::ArithmeticOverflow)?,
        value.denominator(),
    )
}

fn point(control: [i128; 4]) -> Result<[Ratio; 3], CurvePredicateError> {
    let w = ratio(control[3], 1)?;
    Ok([
        div(ratio(control[0], 1)?, w)?,
        div(ratio(control[1], 1)?, w)?,
        div(ratio(control[2], 1)?, w)?,
    ])
}

fn vector_sub(a: [Ratio; 3], b: [Ratio; 3]) -> Result<[Ratio; 3], CurvePredicateError> {
    Ok([sub(a[0], b[0])?, sub(a[1], b[1])?, sub(a[2], b[2])?])
}

fn dot(a: [Ratio; 3], b: [Ratio; 3]) -> Result<Ratio, CurvePredicateError> {
    add(add(mul(a[0], b[0])?, mul(a[1], b[1])?)?, mul(a[2], b[2])?)
}

fn is_zero_vector(v: [Ratio; 3]) -> bool {
    v.iter().all(|component| component.numerator() == 0)
}

/// Check a set of homogeneous controls from one or more spans against one line.
pub(crate) fn share_supporting_line(controls: &[[i128; 4]]) -> bool {
    controls.len() >= 2 && matches!(line_data(controls), Ok(Some(_)))
}

fn line_data(controls: &[[i128; 4]]) -> Result<Option<LineData>, CurvePredicateError> {
    let origin = point(controls[0])?;
    let mut direction = None;
    let mut points = Vec::with_capacity(controls.len());
    for control in controls {
        let p = point(*control)?;
        let delta = vector_sub(p, origin)?;
        if !is_zero_vector(delta) && direction.is_none() {
            direction = Some(delta);
        }
        points.push(delta);
    }
    let Some(direction) = direction else {
        return Err(CurvePredicateError::DegenerateCurve);
    };
    for delta in points {
        let determinants = [
            sub(mul(direction[1], delta[2])?, mul(direction[2], delta[1])?)?,
            sub(mul(direction[2], delta[0])?, mul(direction[0], delta[2])?)?,
            sub(mul(direction[0], delta[1])?, mul(direction[1], delta[0])?)?,
        ];
        if !is_zero_vector(determinants) {
            return Ok(None);
        }
    }
    Ok(Some((origin, direction)))
}

fn circular_quadratic_data(
    span: &RationalBezierSpan,
) -> Result<Option<CircleData>, CurvePredicateError> {
    let p0 = point(span.controls[0])?;
    let p2 = point(span.controls[2])?;
    let control_points = [p0, point(span.controls[1])?, p2];
    let u = vector_sub(control_points[1], control_points[0])?;
    let v = vector_sub(control_points[2], control_points[0])?;
    let normal = [
        sub(mul(u[1], v[2])?, mul(u[2], v[1])?)?,
        sub(mul(u[2], v[0])?, mul(u[0], v[2])?)?,
        sub(mul(u[0], v[1])?, mul(u[1], v[0])?)?,
    ];
    if is_zero_vector(normal) {
        return Ok(None);
    }
    let h0 = span.controls[0];
    let h1 = span.controls[1];
    let h2 = span.controls[2];
    let tangent0 = homogeneous_tangent(h0, h1)?;
    let tangent1 = homogeneous_tangent(h1, h2)?;
    if is_zero_vector(tangent0) || is_zero_vector(tangent1) {
        return Ok(None);
    }
    let chord = vector_sub(p2, p0)?;
    let in_plane_perpendicular = [
        sub(mul(normal[1], chord[2])?, mul(normal[2], chord[1])?)?,
        sub(mul(normal[2], chord[0])?, mul(normal[0], chord[2])?)?,
        sub(mul(normal[0], chord[1])?, mul(normal[1], chord[0])?)?,
    ];
    let matrix00 = dot(vector_sub(p2, p0)?, tangent0)?;
    let matrix01 = dot(in_plane_perpendicular, tangent0)?;
    let matrix10 = dot(vector_sub(p2, p0)?, tangent1)?;
    let matrix11 = dot(in_plane_perpendicular, tangent1)?;
    let determinant = sub(mul(matrix00, matrix11)?, mul(matrix10, matrix01)?)?;
    if determinant.numerator() == 0 {
        // A semicircular span has parallel endpoint tangent normals. It is a
        // valid circle, but needs a different exact candidate-center route.
        return Ok(None);
    }
    let rhs = matrix10;
    let a_numerator = mul(matrix01, rhs)?;
    let a = div(neg(a_numerator)?, determinant)?;
    let b = div(mul(matrix00, rhs)?, determinant)?;
    let center = [
        add(
            p0[0],
            add(
                mul(a, vector_sub(p2, p0)?[0])?,
                mul(b, in_plane_perpendicular[0])?,
            )?,
        )?,
        add(
            p0[1],
            add(
                mul(a, vector_sub(p2, p0)?[1])?,
                mul(b, in_plane_perpendicular[1])?,
            )?,
        )?,
        add(
            p0[2],
            add(
                mul(a, vector_sub(p2, p0)?[2])?,
                mul(b, in_plane_perpendicular[2])?,
            )?,
        )?,
    ];
    let radius_vector = vector_sub(p0, center)?;
    let radius_squared = dot(radius_vector, radius_vector)?;
    if radius_squared.numerator() <= 0
        || !quadratic_conic_identity(span, center, normal, radius_squared)?
    {
        return Ok(None);
    }
    Ok(Some((center, normal, radius_squared)))
}

fn homogeneous_tangent(
    first: [i128; 4],
    second: [i128; 4],
) -> Result<[Ratio; 3], CurvePredicateError> {
    let mut tangent = [ratio(0, 1)?; 3];
    for axis in 0..3 {
        let left = second[axis]
            .checked_mul(first[3])
            .ok_or(CurvePredicateError::ArithmeticOverflow)?;
        let right = first[axis]
            .checked_mul(second[3])
            .ok_or(CurvePredicateError::ArithmeticOverflow)?;
        tangent[axis] = ratio(
            left.checked_sub(right)
                .ok_or(CurvePredicateError::ArithmeticOverflow)?,
            1,
        )?;
    }
    Ok(tangent)
}

fn quadratic_conic_identity(
    span: &RationalBezierSpan,
    center: [Ratio; 3],
    normal: [Ratio; 3],
    radius_squared: Ratio,
) -> Result<bool, CurvePredicateError> {
    // The plane identity is linear in homogeneous controls, so its Bernstein
    // coefficients must all vanish.
    for h in &span.controls {
        let p = [ratio(h[0], 1)?, ratio(h[1], 1)?, ratio(h[2], 1)?];
        let center_scaled = [
            mul(center[0], ratio(h[3], 1)?)?,
            mul(center[1], ratio(h[3], 1)?)?,
            mul(center[2], ratio(h[3], 1)?)?,
        ];
        let rel = vector_sub(p, center_scaled)?;
        if dot(normal, rel)?.numerator() != 0 {
            return Ok(false);
        }
    }
    // A circle is the intersection of this plane and its coaxial cylinder.
    // The shared exact module certifies that the homogeneous quadratic form
    // vanishes identically over the complete Bezier span.
    let one = ratio(1, 1)?;
    let zero = ratio(0, 1)?;
    let mut form = [[zero; 4]; 4];
    for axis in 0..3 {
        form[axis][axis] = one;
        form[axis][3] = neg(center[axis])?;
        form[3][axis] = neg(center[axis])?;
    }
    let center_norm = add(
        add(mul(center[0], center[0])?, mul(center[1], center[1])?)?,
        mul(center[2], center[2])?,
    )?;
    form[3][3] = sub(center_norm, radius_squared)?;
    crate::exact::homogeneous_quadratic_form_vanishes_on_bezier(&span.controls, &form)
        .map_err(|_| CurvePredicateError::ArithmeticOverflow)
}

/// Conservative decision for offset construction at this milestone. Exact
/// line/arc profile constructors are consumed by the construction layer; a
/// general rational offset is refused until a continuous-domain deviation
/// certificate is implemented. This function never uses samples to admit.
pub fn certify_general_offset(
    _span: &RationalBezierSpan,
    requested_bound_mm: crate::edge_ops::RationalMeasure,
) -> OffsetCertification {
    OffsetCertification::Refused {
        requested_bound_mm,
        reason: "no continuous-domain offset-deviation certificate is implemented for general rational spans",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn h(x: i128, y: i128, z: i128, w: i128) -> [i128; 4] {
        [x, y, z, w]
    }

    #[test]
    fn exact_line_predicate_is_rigid_motion_and_scale_invariant() {
        let base = RationalBezierSpan {
            degree: 3,
            controls: vec![h(0, 0, 0, 1), h(2, 0, 0, 1), h(4, 0, 0, 1), h(6, 0, 0, 1)],
        };
        let translated_rotated_scaled = RationalBezierSpan {
            degree: 3,
            controls: vec![
                h(14, -6, 10, 2),
                h(14, -2, 10, 2),
                h(14, 2, 10, 2),
                h(14, 6, 10, 2),
            ],
        };
        assert_eq!(curve_type(&base).unwrap(), CurveType::Line);
        assert_eq!(
            curve_type(&translated_rotated_scaled).unwrap(),
            CurveType::Line
        );
    }

    #[test]
    fn generated_lines_and_arcs_are_invariant_under_rigid_motion_and_scale() {
        let base_line = [[0, 0, 0, 1], [1, 0, 0, 1]];
        let base_arc = [[1, 0, 0, 1], [1, 1, 0, 1], [0, 2, 0, 2]];
        for seed in 1..=50_i128 {
            let line = RationalBezierSpan {
                degree: 1,
                controls: transform_controls(&base_line, seed),
            };
            let arc = RationalBezierSpan {
                degree: 2,
                controls: transform_controls(&base_arc, seed),
            };
            assert_eq!(curve_type(&line).unwrap(), CurveType::Line, "seed {seed}");
            assert_eq!(
                curve_type(&arc).unwrap(),
                CurveType::CircularArc,
                "seed {seed}"
            );
        }
    }

    #[test]
    fn generated_constant_frames_are_invariant_under_axis_permutation_and_scale() {
        for seed in 1..=50_i128 {
            let axis = (seed as usize) % 3;
            let scale = seed % 11 + 1;
            let mut vector = [0; 3];
            vector[axis] = scale;
            let field = RationalVectorField {
                numerator_controls: vec![vector, [vector[0] * 2, vector[1] * 2, vector[2] * 2]],
                denominator_controls: vec![1, 2],
            };
            let expected = std::array::from_fn(|component| ratio(vector[component], 1).unwrap());
            assert_eq!(
                classify_frame_field(&field).unwrap(),
                FrameClassification::Constant(expected),
                "seed {seed}"
            );
        }
    }

    fn transform_controls<const N: usize>(controls: &[[i128; N]], seed: i128) -> Vec<[i128; N]> {
        controls
            .iter()
            .map(|control| {
                let mut transformed = *control;
                let scale = seed % 7 + 1;
                let rotation = (seed as usize) % 3;
                let source = [control[0], control[1], control[2]];
                let rotated = match rotation {
                    0 => [source[0], source[1], source[2]],
                    1 => [-source[1], source[0], source[2]],
                    _ => [source[0], -source[2], source[1]],
                };
                for axis in 0..3 {
                    transformed[axis] = scale * rotated[axis] + (seed + axis as i128) * control[3];
                }
                transformed
            })
            .collect()
    }

    #[test]
    fn exact_quarter_circle_is_verified_by_conic_identity() {
        let rational_quarter = RationalBezierSpan {
            degree: 2,
            controls: vec![h(1, 0, 0, 1), h(1, 1, 0, 1), h(0, 2, 0, 2)],
        };
        let classified = classify_curve(&rational_quarter).unwrap();
        assert_eq!(classified.curve_type, CurveType::CircularArc);
        let CurveGeometry::CircularArc {
            center,
            radius_squared,
            ..
        } = classified.geometry
        else {
            panic!("expected exact circular arc")
        };
        assert_eq!(center, [ratio(0, 1).unwrap(); 3]);
        assert_eq!(radius_squared, ratio(1, 1).unwrap());
    }

    #[test]
    fn degree_elevated_exact_circle_remains_conservatively_unclassified() {
        let elevated = RationalBezierSpan {
            degree: 3,
            controls: vec![h(3, 0, 0, 3), h(3, 2, 0, 3), h(2, 4, 0, 4), h(0, 6, 0, 6)],
        };
        assert_eq!(curve_type(&elevated).unwrap(), CurveType::RationalSpline);
    }

    #[test]
    fn noncircular_quadratic_is_not_admitted_as_an_arc() {
        let parabola = RationalBezierSpan {
            degree: 2,
            controls: vec![h(0, 0, 0, 1), h(1, 2, 0, 1), h(2, 0, 0, 1)],
        };
        assert_eq!(curve_type(&parabola).unwrap(), CurveType::RationalSpline);
    }

    #[test]
    fn a_one_coefficient_circle_perturbation_fails_the_whole_span_identity() {
        let perturbed = RationalBezierSpan {
            degree: 2,
            controls: vec![h(1, 0, 0, 1), h(1, 1, 1, 1), h(0, 2, 0, 2)],
        };
        assert_eq!(curve_type(&perturbed).unwrap(), CurveType::RationalSpline);
    }

    #[test]
    fn invalid_weights_and_overflow_are_not_admitted() {
        let invalid = RationalBezierSpan {
            degree: 1,
            controls: vec![h(0, 0, 0, 1), h(1, 0, 0, 0)],
        };
        assert_eq!(
            classify_curve(&invalid),
            Err(CurvePredicateError::NonPositiveWeight)
        );
        let overflow = RationalBezierSpan {
            degree: 2,
            controls: vec![h(i128::MAX, 0, 0, 1), h(0, i128::MAX, 0, 1), h(0, 0, 0, 1)],
        };
        assert_eq!(
            classify_curve(&overflow),
            Err(CurvePredicateError::ArithmeticOverflow)
        );
    }

    #[test]
    fn general_offset_is_never_claimed_without_a_bound() {
        let span = RationalBezierSpan {
            degree: 2,
            controls: vec![h(0, 0, 0, 1), h(1, 1, 0, 1), h(2, 0, 0, 1)],
        };
        assert!(matches!(
            certify_general_offset(
                &span,
                crate::edge_ops::RationalMeasure {
                    numerator: 1,
                    denominator: 1000
                },
            ),
            OffsetCertification::Refused { .. }
        ));
    }

    #[test]
    fn frame_constancy_is_a_homogeneous_identity() {
        let constant = RationalVectorField {
            numerator_controls: vec![[2, 0, 0], [6, 0, 0], [10, 0, 0]],
            denominator_controls: vec![2, 6, 10],
        };
        assert_eq!(
            classify_frame_field(&constant).unwrap(),
            FrameClassification::Constant([
                ratio(1, 1).unwrap(),
                ratio(0, 1).unwrap(),
                ratio(0, 1).unwrap()
            ]),
        );
        let varying = RationalVectorField {
            numerator_controls: vec![[1, 0, 0], [0, 1, 0]],
            denominator_controls: vec![1, 1],
        };
        assert_eq!(
            classify_frame_field(&varying).unwrap(),
            FrameClassification::Variable
        );
    }
}
