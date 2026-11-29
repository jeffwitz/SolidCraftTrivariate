//! Local signed-curvature status for planar offsets.
//!
//! This certificate covers the local offset derivative only. It does not
//! establish injectivity, winding, loop clearance, or solid validity.

use super::curves::RationalBezierSpan;
use super::offset::{
    planar_hodograph_polynomials, validate_request, OffsetRefusal, OffsetRequest, OffsetSide,
};
use super::RationalMeasure;
use crate::exact::polynomial::{
    add, certify_strict_positive_bernstein, degree, derivative, evaluate, mul,
    polynomial_bernstein_range, power_to_bernstein, scale, sqrt_enclosure, sub, Polynomial,
    StrictPositivityError,
};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};

type Q = BigRational;
const MAX_VALIDITY_NODES: usize = 4096;
const MAX_VALIDITY_DEPTH: usize = 64;
const SQRT_BITS: usize = 128;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocalValidityRequest {
    pub source: RationalBezierSpan,
    pub interval: [RationalMeasure; 2],
    pub side: OffsetSide,
    pub distance_mm: RationalMeasure,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LocalCurvatureStatus {
    Regular,
    OrientationReversed,
    SingularEverywhere,
    KnownSingularPoint,
    SourceDegenerate,
    Unresolved,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GlobalValidityStatus {
    NotAssessed,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocalValidityInterval {
    pub parameter_interval: [RationalMeasure; 2],
    pub status: LocalCurvatureStatus,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocalValidityReport {
    pub status: LocalCurvatureStatus,
    pub global_validity: GlobalValidityStatus,
    pub intervals: Vec<LocalValidityInterval>,
    pub known_singular_parameters: Vec<RationalMeasure>,
    pub method: String,
}

#[derive(Debug, Clone)]
struct Range {
    lo: Q,
    hi: Q,
}

#[derive(Debug, Clone)]
struct Data {
    speed: Polynomial,
    signed_offset_cross: Polynomial,
    difference_square: Polynomial,
}

/// Certify only the local signed offset derivative factor over the source span.
pub fn certify_local_offset_validity(
    request: LocalValidityRequest,
) -> Result<LocalValidityReport, OffsetRefusal> {
    let base = OffsetRequest {
        source: request.source.clone(),
        interval: request.interval,
        side: request.side,
        distance_mm: request.distance_mm,
    };
    validate_request(&base)?;
    let (_, _, w, dx, dy) = planar_hodograph_polynomials(&request.source)?;
    let speed = add(&mul(&dx, &dx), &mul(&dy, &dy));
    let signed = measure(request.distance_mm)?
        * match request.side {
            OffsetSide::Left => Q::one(),
            OffsetSide::Right => -Q::one(),
        };
    let cross = sub(&mul(&dx, &derivative(&dy)), &mul(&dy, &derivative(&dx)));
    let signed_offset_cross = mul(&mul(&cross, &w), &scale(&w, &signed));
    let difference_square = sub(
        &mul(&mul(&speed, &speed), &speed),
        &mul(&signed_offset_cross, &signed_offset_cross),
    );
    let data = Data {
        speed,
        signed_offset_cross,
        difference_square,
    };
    let mut intervals = Vec::new();
    let mut singular_points = Vec::new();
    let mut visited = 0;
    let mut globally_singular = false;
    let mut source_degenerate = false;
    let mut source_regular = false;
    let speed_controls = power_to_bernstein(&data.speed, degree(&data.speed))
        .map_err(|_| OffsetRefusal::ArithmeticFailure)?;
    match certify_strict_positive_bernstein(&speed_controls, MAX_VALIDITY_NODES, MAX_VALIDITY_DEPTH)
    {
        Ok(_) => source_regular = true,
        Err(StrictPositivityError::NonPositive) => source_degenerate = true,
        Err(StrictPositivityError::BudgetExceeded) => {}
    }
    if source_degenerate {
        intervals.push(LocalValidityInterval {
            parameter_interval: request.interval,
            status: LocalCurvatureStatus::SourceDegenerate,
        });
    } else if source_regular
        && polynomial_is_zero(&data.difference_square)
        && evaluate(&data.signed_offset_cross, &Q::zero()).is_positive()
    {
        globally_singular = true;
        intervals.push(LocalValidityInterval {
            parameter_interval: request.interval,
            status: LocalCurvatureStatus::SingularEverywhere,
        });
    } else {
        classify_interval(
            &data,
            &request,
            &Q::zero(),
            &Q::one(),
            0,
            &mut visited,
            &mut intervals,
            &mut singular_points,
        )?;
    }
    let status = aggregate_status(
        &intervals,
        globally_singular,
        source_degenerate,
        !singular_points.is_empty(),
    );
    Ok(LocalValidityReport {
        status,
        global_validity: GlobalValidityStatus::NotAssessed,
        intervals,
        known_singular_parameters: singular_points,
        method: "exact signed-curvature factor enclosure using rational Bernstein subdivision"
            .to_owned(),
    })
}

fn classify_interval(
    data: &Data,
    request: &LocalValidityRequest,
    start: &Q,
    end: &Q,
    depth: usize,
    visited: &mut usize,
    output: &mut Vec<LocalValidityInterval>,
    singular_points: &mut Vec<RationalMeasure>,
) -> Result<(), OffsetRefusal> {
    *visited += 1;
    if *visited > MAX_VALIDITY_NODES {
        output.push(interval_record(
            request,
            start,
            end,
            LocalCurvatureStatus::Unresolved,
        )?);
        return Ok(());
    }
    if let Some(point) = singular_witness(data, start)? {
        singular_points.push(physical_parameter(request.interval, &point)?);
    }
    if let Some(point) = singular_witness(data, end)? {
        singular_points.push(physical_parameter(request.interval, &point)?);
    }
    let factor = factor_range(data, start, end)?;
    match factor {
        Some(range) if range.lo.is_positive() => {
            output.push(interval_record(
                request,
                start,
                end,
                LocalCurvatureStatus::Regular,
            )?);
            return Ok(());
        }
        Some(range) if range.hi.is_negative() => {
            output.push(interval_record(
                request,
                start,
                end,
                LocalCurvatureStatus::OrientationReversed,
            )?);
            return Ok(());
        }
        _ => {}
    }
    if depth >= MAX_VALIDITY_DEPTH {
        output.push(interval_record(
            request,
            start,
            end,
            LocalCurvatureStatus::Unresolved,
        )?);
        return Ok(());
    }
    let middle = (start + end) / BigInt::from(2);
    classify_interval(
        data,
        request,
        start,
        &middle,
        depth + 1,
        visited,
        output,
        singular_points,
    )?;
    classify_interval(
        data,
        request,
        &middle,
        end,
        depth + 1,
        visited,
        output,
        singular_points,
    )
}

fn factor_range(data: &Data, start: &Q, end: &Q) -> Result<Option<Range>, OffsetRefusal> {
    let speed = polynomial_range(&data.speed, start, end)?;
    if !speed.lo.is_positive() {
        return Ok(None);
    }
    let cross = polynomial_range(&data.signed_offset_cross, start, end)?;
    let sqrt_lo = sqrt_enclosure(&speed.lo, SQRT_BITS)
        .map_err(|_| OffsetRefusal::ArithmeticFailure)?
        .0;
    let sqrt_hi = sqrt_enclosure(&speed.hi, SQRT_BITS)
        .map_err(|_| OffsetRefusal::ArithmeticFailure)?
        .1;
    let speed_three_halves = Range {
        lo: &sqrt_lo * &sqrt_lo * &sqrt_lo,
        hi: &sqrt_hi * &sqrt_hi * &sqrt_hi,
    };
    Ok(Some(speed_three_halves.sub(&cross)))
}

fn singular_witness(data: &Data, parameter: &Q) -> Result<Option<Q>, OffsetRefusal> {
    let speed = evaluate(&data.speed, parameter);
    let signed_cross = evaluate(&data.signed_offset_cross, parameter);
    if speed.is_positive()
        && signed_cross.is_positive()
        && &speed * &speed * &speed == &signed_cross * &signed_cross
    {
        Ok(Some(parameter.clone()))
    } else {
        Ok(None)
    }
}

fn interval_record(
    request: &LocalValidityRequest,
    start: &Q,
    end: &Q,
    status: LocalCurvatureStatus,
) -> Result<LocalValidityInterval, OffsetRefusal> {
    Ok(LocalValidityInterval {
        parameter_interval: [
            physical_parameter(request.interval, start)?,
            physical_parameter(request.interval, end)?,
        ],
        status,
    })
}

fn physical_parameter(
    domain: [RationalMeasure; 2],
    local: &Q,
) -> Result<RationalMeasure, OffsetRefusal> {
    let start = measure(domain[0])?;
    let width = measure(domain[1])? - &start;
    to_measure(&(start + width * local))
}

fn polynomial_range(power: &Polynomial, start: &Q, end: &Q) -> Result<Range, OffsetRefusal> {
    let (lo, hi) = polynomial_bernstein_range(power, degree(power), start, end)
        .map_err(|_| OffsetRefusal::ArithmeticFailure)?;
    Ok(Range { lo, hi })
}

fn aggregate_status(
    intervals: &[LocalValidityInterval],
    globally_singular: bool,
    source_degenerate: bool,
    has_singular_point: bool,
) -> LocalCurvatureStatus {
    if source_degenerate {
        return LocalCurvatureStatus::SourceDegenerate;
    }
    if globally_singular {
        return LocalCurvatureStatus::SingularEverywhere;
    }
    if has_singular_point {
        return LocalCurvatureStatus::KnownSingularPoint;
    }
    if intervals
        .iter()
        .any(|item| item.status == LocalCurvatureStatus::Unresolved)
    {
        return LocalCurvatureStatus::Unresolved;
    }
    if intervals
        .iter()
        .all(|item| item.status == LocalCurvatureStatus::Regular)
    {
        LocalCurvatureStatus::Regular
    } else if intervals
        .iter()
        .all(|item| item.status == LocalCurvatureStatus::OrientationReversed)
    {
        LocalCurvatureStatus::OrientationReversed
    } else {
        LocalCurvatureStatus::Unresolved
    }
}

fn polynomial_is_zero(polynomial: &Polynomial) -> bool {
    polynomial.iter().all(Zero::is_zero)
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

fn to_measure(value: &Q) -> Result<RationalMeasure, OffsetRefusal> {
    Ok(RationalMeasure {
        numerator: value
            .numer()
            .to_i128()
            .ok_or(OffsetRefusal::ArithmeticFailure)?,
        denominator: value
            .denom()
            .to_i128()
            .ok_or(OffsetRefusal::ArithmeticFailure)?,
    })
}

impl Range {
    fn sub(&self, other: &Self) -> Self {
        Self {
            lo: &self.lo - &other.hi,
            hi: &self.hi - &other.lo,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request(controls: Vec<[i128; 4]>, degree: usize, distance: i128) -> LocalValidityRequest {
        LocalValidityRequest {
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

    #[test]
    fn line_offset_is_locally_regular_but_global_validity_is_not_assessed() {
        let input = request(vec![[0, 0, 0, 1], [3, 4, 0, 1]], 1, 1);
        let report = certify_local_offset_validity(input).unwrap();
        assert_eq!(report.status, LocalCurvatureStatus::Regular);
        assert_eq!(report.global_validity, GlobalValidityStatus::NotAssessed);
    }

    #[test]
    fn inward_circle_offset_reports_known_singular_map_separately() {
        let circle = vec![[1, 0, 0, 1], [1, 1, 0, 1], [0, 2, 0, 2]];
        let report = certify_local_offset_validity(request(circle, 2, 1)).unwrap();
        assert_eq!(report.status, LocalCurvatureStatus::SingularEverywhere);
        assert_eq!(report.global_validity, GlobalValidityStatus::NotAssessed);
    }

    #[test]
    fn excessive_inward_offset_reports_orientation_reversal() {
        let circle = vec![[1, 0, 0, 1], [1, 1, 0, 1], [0, 2, 0, 2]];
        let report = certify_local_offset_validity(request(circle, 2, 2)).unwrap();
        assert_eq!(report.status, LocalCurvatureStatus::OrientationReversed);
    }
    #[test]
    fn circle_requests_straddle_the_exact_local_limit() {
        for (n, d, expected) in [
            (1, 2, LocalCurvatureStatus::Regular),
            (99, 100, LocalCurvatureStatus::Regular),
            (1, 1, LocalCurvatureStatus::SingularEverywhere),
            (101, 100, LocalCurvatureStatus::OrientationReversed),
        ] {
            let mut input = request(vec![[1, 0, 0, 1], [1, 1, 0, 1], [0, 2, 0, 2]], 2, 1);
            input.distance_mm = RationalMeasure {
                numerator: n,
                denominator: d,
            };
            let report = certify_local_offset_validity(input).unwrap();
            assert_eq!(report.status, expected, "distance {n}/{d}");
        }
    }
}
