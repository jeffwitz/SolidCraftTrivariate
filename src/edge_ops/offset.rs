//! Exact planar rational-Bezier offsets admitted by an algebraic hodograph
//! certificate. General offsets without a rational unit normal are refused;
//! no sampled fit is treated as an offset certificate.
//! This algebraic primitive does not certify offset regularity, absence of
//! self-intersections, clearance from other loops, or solid admissibility.

use crate::edge_ops::curves::RationalBezierSpan;
use crate::edge_ops::RationalMeasure;
use crate::exact::polynomial::{
    add as add_poly, bernstein_to_power, certify_strict_positive_bernstein,
    common_factor as common_polynomial_factor, degree as degree_of, derivative, evaluate,
    exact_div as exact_div_poly, is_zero as is_zero_poly, mul as mul_poly, polynomial_square_root,
    power_to_bernstein, scale as scale_poly, sub as sub_poly, Polynomial as Poly,
    StrictPositivityError,
};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::cmp::Ordering;

type Q = BigRational;
const MAX_SOURCE_DEGREE: usize = 12;
const MAX_OUTPUT_DEGREE: usize = 35;
const MAX_NORMAL_CERTIFICATE_NODES: usize = 4096;
const MAX_NORMAL_CERTIFICATE_DEPTH: usize = 64;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OffsetSide {
    Left,
    Right,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OffsetRequest {
    pub source: RationalBezierSpan,
    /// Increasing physical parameter interval represented by the Bezier span.
    pub interval: [RationalMeasure; 2],
    pub side: OffsetSide,
    pub distance_mm: RationalMeasure,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OffsetSpan {
    pub degree: usize,
    pub interval: [RationalMeasure; 2],
    /// Exact homogeneous controls `(xw, yw, zw, w)`, with positive weights.
    pub controls: Vec<[i64; 4]>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum WeightCertificate {
    PositiveBernsteinControls,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OffsetCertificate {
    pub hodograph_degree: usize,
    pub normal_length_degree: usize,
    pub common_factor_degree: usize,
    pub normal_positive_leaves: usize,
    pub normal_positive_depth: usize,
    pub bound_mm: RationalMeasure,
    pub method: String,
    pub weight_certificate: WeightCertificate,
    pub identity: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OffsetKind {
    Exact { certificate: OffsetCertificate },
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OffsetOutput {
    pub spans: Vec<OffsetSpan>,
    pub kind: OffsetKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OffsetRefusal {
    InvalidControlNet,
    NonPositiveWeight,
    NonPlanar,
    InvalidInterval,
    NonPositiveDistance,
    DegenerateHodograph,
    NormalLengthNotPolynomialSquare,
    NormalNotPositiveOnClosedSpan,
    DegreeBudgetExceeded,
    OutputWeightNotStrictlyPositive,
    StoredCoefficientOverflow,
    ArithmeticFailure,
    OffsetNotCertifiable,
}

/// Construct an exact offset when the planar rational hodograph has an exact
/// positive polynomial square root. The predicate is an identity over the
/// complete span, not a curve-type dispatch or a numerical fit.
pub fn offset_planar_bezier(request: OffsetRequest) -> Result<OffsetOutput, OffsetRefusal> {
    validate_request(&request)?;
    let (x, y, w, dx, dy) = planar_hodograph_polynomials(&request.source)?;
    let (speed, normal_positivity) = certified_speed(&dx, &dy)?;
    let normal_degree = degree_of(&speed);
    let (components, common_factor_degree) =
        offset_components(&request, &x, &y, &w, &dx, &dy, &speed)?;
    let output_degree = components.iter().map(degree_of).max().unwrap_or(0);
    if output_degree > MAX_OUTPUT_DEGREE {
        return Err(OffsetRefusal::DegreeBudgetExceeded);
    }
    let bernstein: Vec<Vec<Q>> = components
        .iter()
        .map(|p| power_to_bernstein(p, output_degree).map_err(|_| OffsetRefusal::ArithmeticFailure))
        .collect::<Result<_, _>>()?;
    let spans = positive_output_spans(bernstein, request.interval, output_degree)?;
    Ok(OffsetOutput {
        spans,
        kind: OffsetKind::Exact {
            certificate: OffsetCertificate {
                hodograph_degree: degree_of(&dx).max(degree_of(&dy)),
                normal_length_degree: normal_degree,
                common_factor_degree,
                normal_positive_leaves: normal_positivity.leaves,
                normal_positive_depth: normal_positivity.max_depth,
                bound_mm: RationalMeasure {
                    numerator: 0,
                    denominator: 1,
                },
                method: "exact rational unit-normal construction".to_owned(),
                weight_certificate: WeightCertificate::PositiveBernsteinControls,
                identity: "Dx^2 + Dy^2 = Q^2 on the complete Bezier span".to_owned(),
            },
        },
    })
}

/// Positive length of a planar rational hodograph numerator over a closed span.
pub(crate) fn certified_speed(
    dx: &Poly,
    dy: &Poly,
) -> Result<(Poly, crate::exact::polynomial::StrictPositivityCertificate), OffsetRefusal> {
    if is_zero_poly(dx) && is_zero_poly(dy) {
        return Err(OffsetRefusal::DegenerateHodograph);
    }
    let zero = Q::zero();
    let one = Q::one();
    if (evaluate(dx, &zero).is_zero() && evaluate(dy, &zero).is_zero())
        || (evaluate(dx, &one).is_zero() && evaluate(dy, &one).is_zero())
    {
        return Err(OffsetRefusal::DegenerateHodograph);
    }
    let speed_sq = add_poly(&mul_poly(dx, dx), &mul_poly(dy, dy));
    let speed =
        polynomial_square_root(&speed_sq).ok_or(OffsetRefusal::NormalLengthNotPolynomialSquare)?;
    let speed_bernstein = power_to_bernstein(&speed, degree_of(&speed))
        .map_err(|_| OffsetRefusal::ArithmeticFailure)?;
    let normal_positivity = certify_strict_positive_bernstein(
        &speed_bernstein,
        MAX_NORMAL_CERTIFICATE_NODES,
        MAX_NORMAL_CERTIFICATE_DEPTH,
    )
    .map_err(|error| match error {
        StrictPositivityError::NonPositive => OffsetRefusal::NormalNotPositiveOnClosedSpan,
        StrictPositivityError::BudgetExceeded => OffsetRefusal::OffsetNotCertifiable,
    })?;
    Ok((speed, normal_positivity))
}

/// Algebraic helper; callers first apply `validate_request` to the same span.
pub(crate) fn planar_hodograph_polynomials(
    span: &RationalBezierSpan,
) -> Result<(Poly, Poly, Poly, Poly, Poly), OffsetRefusal> {
    let controls = &span.controls;
    let x = bernstein_to_power(&controls.iter().map(|c| q(c[0])).collect::<Vec<_>>());
    let y = bernstein_to_power(&controls.iter().map(|c| q(c[1])).collect::<Vec<_>>());
    let w = bernstein_to_power(&controls.iter().map(|c| q(c[3])).collect::<Vec<_>>());
    let dx = sub_poly(
        &mul_poly(&derivative(&x), &w),
        &mul_poly(&x, &derivative(&w)),
    );
    let dy = sub_poly(
        &mul_poly(&derivative(&y), &w),
        &mul_poly(&y, &derivative(&w)),
    );
    Ok((x, y, w, dx, dy))
}

// Split exact output coefficients only when their positive denominator cannot
// yet be represented by positive Bernstein controls. Normalize the entire
// collection once, so shared endpoint controls retain identical stored bits.
fn positive_output_spans(
    net: Vec<Vec<Q>>,
    domain: [RationalMeasure; 2],
    degree: usize,
) -> Result<Vec<OffsetSpan>, OffsetRefusal> {
    let mut stack = vec![(net, Q::zero(), Q::one(), 0usize)];
    let mut leaves = Vec::new();
    let mut visited = 0;
    while let Some((net, a, b, depth)) = stack.pop() {
        visited += 1;
        if visited > MAX_NORMAL_CERTIFICATE_NODES {
            return Err(OffsetRefusal::OffsetNotCertifiable);
        }
        if net[3].iter().all(Signed::is_positive) {
            leaves.push((net, a, b));
            continue;
        }
        if !net[3][0].is_positive() || !net[3][degree].is_positive() {
            return Err(OffsetRefusal::OutputWeightNotStrictlyPositive);
        }
        if depth >= MAX_NORMAL_CERTIFICATE_DEPTH {
            return Err(OffsetRefusal::OffsetNotCertifiable);
        }
        let mut left = Vec::new();
        let mut right = Vec::new();
        for axis in &net {
            let (l, r) = crate::exact::polynomial::split_bernstein_half(axis)
                .map_err(|_| OffsetRefusal::ArithmeticFailure)?;
            left.push(l);
            right.push(r);
        }
        let mid = (&a + &b) / BigInt::from(2);
        stack.push((right, mid.clone(), b, depth + 1));
        stack.push((left, a, mid, depth + 1));
    }
    let flattened: Vec<Vec<Q>> = (0..4)
        .map(|axis| {
            leaves
                .iter()
                .flat_map(|(net, _, _)| net[axis].iter().cloned())
                .collect()
        })
        .collect();
    let stored = homogeneous_i64(&flattened)?;
    let origin = measure(domain[0])?;
    let width = measure(domain[1])? - &origin;
    let parameter = |t: Q| -> Result<RationalMeasure, OffsetRefusal> {
        let v = &origin + &width * t;
        Ok(RationalMeasure {
            numerator: v
                .numer()
                .to_i128()
                .ok_or(OffsetRefusal::StoredCoefficientOverflow)?,
            denominator: v
                .denom()
                .to_i128()
                .ok_or(OffsetRefusal::StoredCoefficientOverflow)?,
        })
    };
    leaves
        .into_iter()
        .enumerate()
        .map(|(i, (_, a, b))| {
            Ok(OffsetSpan {
                degree,
                interval: [parameter(a)?, parameter(b)?],
                controls: stored[i * (degree + 1)..(i + 1) * (degree + 1)].to_vec(),
            })
        })
        .collect()
}

fn offset_components(
    request: &OffsetRequest,
    x: &Poly,
    y: &Poly,
    w: &Poly,
    dx: &Poly,
    dy: &Poly,
    speed: &Poly,
) -> Result<(Vec<Poly>, usize), OffsetRefusal> {
    let signed_distance = match request.side {
        OffsetSide::Left => measure(request.distance_mm)?,
        OffsetSide::Right => -measure(request.distance_mm)?,
    };
    // For a CCW parameter direction, the left unit normal is (-dy, dx)/|D|.
    // The rational curve is A/W and its derivative numerator is D=A'W-AW'.
    let x_offset = add_poly(
        &mul_poly(&x, &speed),
        &scale_poly(&mul_poly(&dy, &w), &(-signed_distance.clone())),
    );
    let y_offset = add_poly(
        &mul_poly(&y, &speed),
        &scale_poly(&mul_poly(&dx, &w), &signed_distance),
    );
    let denominator = mul_poly(&w, &speed);
    let mut components = vec![x_offset, y_offset, vec![Q::zero()], denominator];
    let factor =
        common_polynomial_factor(&components).map_err(|_| OffsetRefusal::ArithmeticFailure)?;
    let common_factor_degree = degree_of(&factor);
    if common_factor_degree > 0 {
        components = components
            .iter()
            .map(|p| exact_div_poly(p, &factor).ok_or(OffsetRefusal::ArithmeticFailure))
            .collect::<Result<Vec<_>, _>>()?;
    }
    if components[3].first().is_some_and(|w| w.is_negative()) {
        components = components
            .iter()
            .map(|p| scale_poly(p, &-Q::one()))
            .collect();
    }
    Ok((components, common_factor_degree))
}

pub(crate) fn validate_request(request: &OffsetRequest) -> Result<(), OffsetRefusal> {
    let span = &request.source;
    if span.degree == 0 || span.degree > MAX_SOURCE_DEGREE || span.controls.len() != span.degree + 1
    {
        return Err(OffsetRefusal::InvalidControlNet);
    }
    if span.controls.iter().any(|c| c[3] <= 0) {
        return Err(OffsetRefusal::NonPositiveWeight);
    }
    if span.controls.iter().any(|c| c[2] != 0) {
        return Err(OffsetRefusal::NonPlanar);
    }
    if request.interval[0].denominator <= 0
        || request.interval[1].denominator <= 0
        || cmp_measure(request.interval[0], request.interval[1])? != Ordering::Less
    {
        return Err(OffsetRefusal::InvalidInterval);
    }
    if !request.distance_mm.is_positive() {
        return Err(OffsetRefusal::NonPositiveDistance);
    }
    Ok(())
}

fn cmp_measure(a: RationalMeasure, b: RationalMeasure) -> Result<Ordering, OffsetRefusal> {
    if a.denominator <= 0 || b.denominator <= 0 {
        return Err(OffsetRefusal::InvalidInterval);
    }
    let left = BigInt::from(a.numerator) * BigInt::from(b.denominator);
    let right = BigInt::from(b.numerator) * BigInt::from(a.denominator);
    Ok(left.cmp(&right))
}

fn q(value: i128) -> Q {
    Q::from_integer(BigInt::from(value))
}
fn measure(value: RationalMeasure) -> Result<Q, OffsetRefusal> {
    if value.denominator <= 0 {
        return Err(OffsetRefusal::ArithmeticFailure);
    }
    Ok(Q::new(
        BigInt::from(value.numerator),
        BigInt::from(value.denominator),
    ))
}
fn homogeneous_i64(bernstein: &[Vec<Q>]) -> Result<Vec<[i64; 4]>, OffsetRefusal> {
    let count = bernstein[0].len();
    let mut rows: Vec<[Q; 4]> = (0..count)
        .map(|_| std::array::from_fn(|_| Q::zero()))
        .collect();
    for axis in 0..4 {
        for i in 0..count {
            rows[i][axis] = bernstein[axis][i].clone();
        }
    }
    let common_den = rows.iter().flatten().fold(BigInt::one(), |acc, q| {
        let d = q.denom();
        (&acc / acc.gcd(d)) * d
    });
    let mut ints: Vec<[BigInt; 4]> = rows
        .iter()
        .map(|row| {
            std::array::from_fn(|axis| row[axis].numer() * (&common_den / row[axis].denom()))
        })
        .collect();
    let divisor = ints
        .iter()
        .flatten()
        .fold(BigInt::zero(), |g, v| g.gcd(&v.abs()));
    if divisor.is_zero() {
        return Err(OffsetRefusal::ArithmeticFailure);
    }
    for row in &mut ints {
        for v in row {
            *v /= &divisor;
        }
    }
    ints.iter()
        .map(|row| {
            let mut out = [0i64; 4];
            for axis in 0..4 {
                out[axis] = row[axis]
                    .to_i64()
                    .ok_or(OffsetRefusal::StoredCoefficientOverflow)?;
            }
            Ok(out)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request(controls: Vec<[i128; 4]>, degree: usize, distance: i128) -> OffsetRequest {
        OffsetRequest {
            source: RationalBezierSpan { degree, controls },
            interval: [
                RationalMeasure {
                    numerator: 0,
                    denominator: 1,
                },
                RationalMeasure {
                    numerator: 1,
                    denominator: 1,
                },
            ],
            side: OffsetSide::Left,
            distance_mm: RationalMeasure {
                numerator: distance,
                denominator: 1,
            },
        }
    }

    fn equals_rational(value: i64, weight: i64, numerator: i64, denominator: i64) -> bool {
        BigInt::from(value) * BigInt::from(denominator)
            == BigInt::from(weight) * BigInt::from(numerator)
    }

    #[test]
    fn pythagorean_line_offset_is_exact_and_has_positive_weights() {
        let input = request(vec![[0, 0, 0, 1], [3, 4, 0, 1]], 1, 1);
        let output = offset_planar_bezier(input).unwrap();
        let span = &output.spans[0];
        assert_eq!(span.degree, 1);
        assert!(span.controls.iter().all(|c| c[3] > 0));
        assert!(equals_rational(
            span.controls[0][0],
            span.controls[0][3],
            -4,
            5
        ));
        assert!(equals_rational(
            span.controls[0][1],
            span.controls[0][3],
            3,
            5
        ));
        assert!(equals_rational(
            span.controls[1][0],
            span.controls[1][3],
            11,
            5
        ));
        assert!(equals_rational(
            span.controls[1][1],
            span.controls[1][3],
            23,
            5
        ));
        match output.kind {
            OffsetKind::Exact { certificate } => {
                assert_eq!(
                    certificate.bound_mm,
                    RationalMeasure {
                        numerator: 0,
                        denominator: 1
                    }
                );
                assert_eq!(certificate.normal_length_degree, 0);
            }
        }
    }

    #[test]
    fn rational_circle_arc_offset_is_exact_without_circle_dispatch() {
        // Homogeneous quadratic for ( (1-t^2)/(1+t^2), 2t/(1+t^2) ).
        let mut input = request(vec![[1, 0, 0, 1], [1, 1, 0, 1], [0, 2, 0, 2]], 2, 1);
        input.distance_mm = RationalMeasure {
            numerator: 1,
            denominator: 4,
        };
        let output = offset_planar_bezier(input).unwrap();
        let span = &output.spans[0];
        assert_eq!(span.degree, 2);
        assert!(equals_rational(
            span.controls[0][0],
            span.controls[0][3],
            3,
            4
        ));
        assert!(equals_rational(
            span.controls[0][1],
            span.controls[0][3],
            0,
            1
        ));
        assert!(span.controls.iter().all(|c| c[3] > 0));
    }

    #[test]
    fn degree_elevated_ph_cubic_passes_the_full_span_square_identity() {
        let controls = vec![
            [0, 0, 0, 12],
            [3, 0, 0, 12],
            [6, 2, 0, 12],
            [8, 6, 0, 12],
            [8, 12, 0, 12],
        ];
        let output = offset_planar_bezier(request(controls, 4, 1)).unwrap();
        let certificate = match output.kind {
            OffsetKind::Exact { certificate } => certificate,
        };
        assert_eq!(certificate.hodograph_degree, 2);
        assert_eq!(certificate.normal_length_degree, 2);
        assert!(output.spans[0].controls.iter().all(|c| c[3] > 0));
    }

    #[test]
    fn generic_rational_parabola_and_invalid_inputs_are_typed_refusals() {
        let generic = request(vec![[0, 0, 0, 2], [1, 0, 0, 2], [2, 2, 0, 2]], 2, 1);
        assert_eq!(
            offset_planar_bezier(generic),
            Err(OffsetRefusal::NormalLengthNotPolynomialSquare)
        );

        let mut nonplanar = request(vec![[0, 0, 0, 1], [1, 0, 1, 1]], 1, 1);
        assert_eq!(
            offset_planar_bezier(nonplanar.clone()),
            Err(OffsetRefusal::NonPlanar)
        );
        nonplanar.source.controls[1][2] = 0;
        nonplanar.source.controls[1][3] = -1;
        assert_eq!(
            offset_planar_bezier(nonplanar),
            Err(OffsetRefusal::NonPositiveWeight)
        );
    }

    #[test]
    fn zero_endpoint_hodograph_is_refused_as_degenerate_before_square_test() {
        // B(t) = (t^2, t^3), whose planar hodograph vanishes at t=0.
        let cusp = request(
            vec![[0, 0, 0, 3], [0, 0, 0, 3], [1, 0, 0, 3], [3, 3, 0, 3]],
            3,
            1,
        );
        assert_eq!(
            offset_planar_bezier(cusp),
            Err(OffsetRefusal::DegenerateHodograph)
        );
    }

    #[test]
    fn strictly_positive_bernstein_polynomial_is_proved_by_exact_subdivision() {
        use crate::exact::polynomial::{certify_strict_positive_bernstein, StrictPositivityError};

        // (t - 1/2)^2 + 1/100 is positive, though its middle Bernstein
        // coefficient on the full interval is negative.
        let controls = [
            Q::new(BigInt::from(13), BigInt::from(50)),
            Q::new(BigInt::from(-12), BigInt::from(50)),
            Q::new(BigInt::from(13), BigInt::from(50)),
        ];
        let certificate = certify_strict_positive_bernstein(&controls, 3, 8).unwrap();
        assert_eq!(certificate.leaves, 2);
        assert_eq!(certificate.max_depth, 1);
        assert_eq!(
            certify_strict_positive_bernstein(&controls, 1, 8),
            Err(StrictPositivityError::BudgetExceeded)
        );
    }

    #[test]
    fn positive_ph_span_uses_subdivision_when_source_bernstein_hull_is_signed() {
        // The speed is t^2 - t + 0.26: positive on [0,1], with one negative
        // Bernstein control before subdivision.
        let source = request(
            vec![
                [0, 0, 0, 150],
                [13, 0, 0, 150],
                [1, 0, 0, 150],
                [14, 0, 0, 150],
            ],
            3,
            1,
        );
        let output = offset_planar_bezier(source).unwrap();
        let certificate = match output.kind {
            OffsetKind::Exact { certificate } => certificate,
        };
        assert_eq!(certificate.normal_positive_leaves, 2);
        assert_eq!(certificate.normal_positive_depth, 1);
    }

    #[test]
    fn non_dyadic_double_root_exhausts_budget_as_indeterminate() {
        use crate::exact::polynomial::{certify_strict_positive_bernstein, StrictPositivityError};

        let controls = [
            Q::new(BigInt::from(1), BigInt::from(9)),
            Q::new(BigInt::from(-2), BigInt::from(9)),
            Q::new(BigInt::from(4), BigInt::from(9)),
        ];
        assert_eq!(
            certify_strict_positive_bernstein(&controls, 128, 5),
            Err(StrictPositivityError::BudgetExceeded)
        );
    }
    #[test]
    fn positive_exact_denominator_is_subdivided_with_shared_endpoint_storage() {
        // PH derivative from u=t-1/2,v=1/10. Its speed t²-t+26/100
        // is positive but has a negative middle Bernstein coefficient.
        let input = request(
            vec![
                [0, 0, 0, 300],
                [24, -10, 0, 300],
                [-2, -10, 0, 300],
                [22, 0, 0, 300],
            ],
            3,
            1,
        );
        let output = offset_planar_bezier(input).unwrap();
        assert!(output.spans.len() > 1);
        for span in &output.spans {
            assert!(span.controls.iter().all(|h| h[3] > 0));
        }
        for pair in output.spans.windows(2) {
            assert_eq!(pair[0].controls.last(), pair[1].controls.first());
            assert_eq!(pair[0].interval[1], pair[1].interval[0]);
        }
        assert_eq!(output.spans[0].interval[0].numerator, 0);
        assert_eq!(output.spans.last().unwrap().interval[1].numerator, 1);
    }
}
