//! Certified planar offset approximation by rational linear Bezier spans.
//!
//! Candidates are quantized only after endpoint enclosures are formed. Each
//! accepted span carries an exact bound from a Bernstein enclosure of the
//! second derivative over its complete source interval.

use super::curves::RationalBezierSpan;
use super::offset::{planar_hodograph_polynomials, OffsetRefusal, OffsetSide};
use super::RationalMeasure;
use crate::exact::polynomial::{
    add, degree, derivative, evaluate, mul, power_to_bernstein, scale, split_bernstein_half,
    sqrt_enclosure, sub, Polynomial,
};
use crate::tolerance::{APPROX, QUANTUM};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::cmp::Ordering;

type Q = BigRational;
const MAX_APPROX_NODES: usize = 4096;
const MAX_APPROX_DEPTH: usize = 32;
const ENDPOINT_SQRT_BITS: usize = 96;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ApproximationRequest {
    pub source: RationalBezierSpan,
    pub interval: [RationalMeasure; 2],
    pub side: OffsetSide,
    pub distance_mm: RationalMeasure,
    pub max_deviation_mm: RationalMeasure,
    pub max_depth: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ApproximationSpan {
    pub degree: usize,
    pub interval: [RationalMeasure; 2],
    pub controls: Vec<[i64; 4]>,
    pub error_bound_mm: RationalMeasure,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ApproximationOutput {
    pub spans: Vec<ApproximationSpan>,
    pub bound_mm: RationalMeasure,
    pub method: String,
    pub domain: [RationalMeasure; 2],
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ApproximationRefusal {
    InvalidRequest,
    DegenerateHodograph,
    UnresolvedSpeedBound,
    ErrorBudgetExceeded,
    SubdivisionBudgetExceeded,
    CoefficientOverflow,
    ArithmeticFailure,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct Range {
    lo: Q,
    hi: Q,
}

#[derive(Debug, Clone)]
struct Endpoint {
    grid_x: BigInt,
    grid_y: BigInt,
    error_x: Q,
    error_y: Q,
}

#[derive(Debug, Clone)]
struct SourceData {
    x: Polynomial,
    y: Polynomial,
    w: Polynomial,
    dx: Polynomial,
    dy: Polynomial,
    speed_sq: Polynomial,
    d: Q,
    side_sign: Q,
}

#[derive(Debug, Clone)]
struct DerivativeControlNets {
    w: Vec<Q>,
    dx: Vec<Q>,
    dy: Vec<Q>,
    dx1: Vec<Q>,
    dy1: Vec<Q>,
    dx2: Vec<Q>,
    dy2: Vec<Q>,
    speed: Vec<Q>,
    speed1: Vec<Q>,
    speed2: Vec<Q>,
    cx2: Vec<Q>,
    cy2: Vec<Q>,
}

/// Approximate a planar rational Bezier offset with a globally certified
/// piecewise-linear rational spline. A refusal never returns partial spans.
pub fn approximate_planar_bezier(
    request: ApproximationRequest,
) -> Result<ApproximationOutput, ApproximationRefusal> {
    let data = source_data(&request)?;
    let derivative_nets = DerivativeControlNets::from_source(&data)?;
    let tolerance = rational(request.max_deviation_mm)?;
    let mut spans = Vec::new();
    let mut visited = 0;
    let max_depth = request.max_depth.min(MAX_APPROX_DEPTH);
    let first = endpoint(&data, &Q::zero())?;
    let last = endpoint(&data, &Q::one())?;
    build_spans(
        &data,
        &request,
        &Q::zero(),
        &Q::one(),
        derivative_nets,
        first,
        last,
        0,
        max_depth,
        &tolerance,
        &mut visited,
        &mut spans,
    )?;
    if spans.is_empty() {
        return Err(ApproximationRefusal::SubdivisionBudgetExceeded);
    }
    let bounds = spans
        .iter()
        .map(|span| rational(span.error_bound_mm))
        .collect::<Result<Vec<_>, _>>()?;
    let bound = bounds
        .into_iter()
        .max_by(Q::cmp)
        .ok_or(ApproximationRefusal::ArithmeticFailure)?;
    Ok(ApproximationOutput {
        spans,
        bound_mm: to_measure(&bound)?,
        method: "Bernstein bound on the full-span second derivative plus outward rational endpoint enclosures".to_owned(),
        domain: request.interval,
    })
}

#[path = "offset_compact.rs"]
mod compact;
pub use compact::compact_planar_bezier;
pub(crate) use compact::compact_parent_contact;

fn source_data(request: &ApproximationRequest) -> Result<SourceData, ApproximationRefusal> {
    validate(request)?;
    let base = super::offset::OffsetRequest {
        source: request.source.clone(),
        interval: request.interval,
        side: request.side,
        distance_mm: request.distance_mm,
    };
    super::offset::validate_request(&base).map_err(map_refusal)?;
    let (x, y, w, dx, dy) = planar_hodograph_polynomials(&request.source).map_err(map_refusal)?;
    let speed_sq = add(&mul(&dx, &dx), &mul(&dy, &dy));
    let d = rational(request.distance_mm)?;
    let side_sign = match request.side {
        OffsetSide::Left => Q::one(),
        OffsetSide::Right => -Q::one(),
    };
    Ok(SourceData {
        x,
        y,
        w,
        dx,
        dy,
        speed_sq,
        d,
        side_sign,
    })
}

fn validate(request: &ApproximationRequest) -> Result<(), ApproximationRefusal> {
    if request.max_depth == 0
        || request.max_deviation_mm.numerator <= 0
        || request.max_deviation_mm.denominator <= 0
        || request.distance_mm.numerator <= 0
        || request.distance_mm.denominator <= 0
        || request.interval[0].denominator <= 0
        || request.interval[1].denominator <= 0
    {
        return Err(ApproximationRefusal::InvalidRequest);
    }
    if compare_measure(request.max_deviation_mm, APPROX)? == Ordering::Greater {
        return Err(ApproximationRefusal::InvalidRequest);
    }
    if compare_measure(request.interval[0], request.interval[1])? != Ordering::Less {
        return Err(ApproximationRefusal::InvalidRequest);
    }
    Ok(())
}

fn build_spans(
    data: &SourceData,
    request: &ApproximationRequest,
    start: &Q,
    end: &Q,
    derivative_nets: DerivativeControlNets,
    first: Endpoint,
    last: Endpoint,
    depth: usize,
    max_depth: usize,
    tolerance: &Q,
    visited: &mut usize,
    output: &mut Vec<ApproximationSpan>,
) -> Result<(), ApproximationRefusal> {
    *visited += 1;
    if *visited > MAX_APPROX_NODES || output.len() >= MAX_APPROX_NODES {
        return Err(ApproximationRefusal::SubdivisionBudgetExceeded);
    }
    let bound = interpolation_bound(data, &derivative_nets, start, end, &first, &last)?;
    if let Some(bound) = bound.as_ref().filter(|bound| *bound <= tolerance) {
        let span = approximation_span(request, start, end, &first, &last, bound.clone())?;
        if compare_measure(span.error_bound_mm, request.max_deviation_mm)? != Ordering::Greater {
            output.push(span);
            return Ok(());
        }
    }
    if depth >= max_depth {
        return Err(if bound.is_none() {
            ApproximationRefusal::UnresolvedSpeedBound
        } else {
            ApproximationRefusal::ErrorBudgetExceeded
        });
    }
    let middle = (start + end) / BigInt::from(2);
    let midpoint = endpoint(data, &middle)?;
    let (left_nets, right_nets) = derivative_nets.split()?;
    build_spans(
        data,
        request,
        start,
        &middle,
        left_nets,
        first.clone(),
        midpoint.clone(),
        depth + 1,
        max_depth,
        tolerance,
        visited,
        output,
    )?;
    build_spans(
        data,
        request,
        &middle,
        end,
        right_nets,
        midpoint,
        last,
        depth + 1,
        max_depth,
        tolerance,
        visited,
        output,
    )
}

fn interpolation_bound(
    data: &SourceData,
    derivative_nets: &DerivativeControlNets,
    start: &Q,
    end: &Q,
    first: &Endpoint,
    last: &Endpoint,
) -> Result<Option<Q>, ApproximationRefusal> {
    let ranges = derivative_nets.ranges();
    let Some((m_x, m_y)) = second_derivative_bounds(data, &ranges)? else {
        return Ok(None);
    };
    let width = end - start;
    let chord_error = (m_x + m_y) * &width * &width / BigInt::from(8);
    let endpoint_error = first.error_x.clone().max(last.error_x.clone())
        + first.error_y.clone().max(last.error_y.clone());
    Ok(Some(chord_error + endpoint_error))
}

#[derive(Debug)]
struct DerivativeRanges {
    w: Range,
    dx: Range,
    dy: Range,
    dx1: Range,
    dy1: Range,
    dx2: Range,
    dy2: Range,
    speed: Range,
    speed1: Range,
    speed2: Range,
    cx2: Range,
    cy2: Range,
}

impl DerivativeControlNets {
    fn from_source(data: &SourceData) -> Result<Self, ApproximationRefusal> {
        let controls = |p: &Polynomial| {
            power_to_bernstein(p, degree(p)).map_err(|_| ApproximationRefusal::ArithmeticFailure)
        };
        let w1 = derivative(&data.w);
        let dx1 = derivative(&data.dx);
        let dy1 = derivative(&data.dy);
        let dx2 = derivative(&dx1);
        let dy2 = derivative(&dy1);
        let speed1 = derivative(&data.speed_sq);
        let speed2 = derivative(&speed1);
        let cx2 = sub(
            &mul(&dx1, &data.w),
            &scale(&mul(&data.dx, &w1), &Q::from_integer(2.into())),
        );
        let cy2 = sub(
            &mul(&dy1, &data.w),
            &scale(&mul(&data.dy, &w1), &Q::from_integer(2.into())),
        );
        Ok(Self {
            w: controls(&data.w)?,
            dx: controls(&data.dx)?,
            dy: controls(&data.dy)?,
            dx1: controls(&dx1)?,
            dy1: controls(&dy1)?,
            dx2: controls(&dx2)?,
            dy2: controls(&dy2)?,
            speed: controls(&data.speed_sq)?,
            speed1: controls(&speed1)?,
            speed2: controls(&speed2)?,
            cx2: controls(&cx2)?,
            cy2: controls(&cy2)?,
        })
    }

    fn ranges(&self) -> DerivativeRanges {
        DerivativeRanges {
            w: control_range(&self.w),
            dx: control_range(&self.dx),
            dy: control_range(&self.dy),
            dx1: control_range(&self.dx1),
            dy1: control_range(&self.dy1),
            dx2: control_range(&self.dx2),
            dy2: control_range(&self.dy2),
            speed: control_range(&self.speed),
            speed1: control_range(&self.speed1),
            speed2: control_range(&self.speed2),
            cx2: control_range(&self.cx2),
            cy2: control_range(&self.cy2),
        }
    }

    fn split(&self) -> Result<(Self, Self), ApproximationRefusal> {
        let (w_l, w_r) = split_controls(&self.w)?;
        let (dx_l, dx_r) = split_controls(&self.dx)?;
        let (dy_l, dy_r) = split_controls(&self.dy)?;
        let (dx1_l, dx1_r) = split_controls(&self.dx1)?;
        let (dy1_l, dy1_r) = split_controls(&self.dy1)?;
        let (dx2_l, dx2_r) = split_controls(&self.dx2)?;
        let (dy2_l, dy2_r) = split_controls(&self.dy2)?;
        let (speed_l, speed_r) = split_controls(&self.speed)?;
        let (speed1_l, speed1_r) = split_controls(&self.speed1)?;
        let (speed2_l, speed2_r) = split_controls(&self.speed2)?;
        let (cx2_l, cx2_r) = split_controls(&self.cx2)?;
        let (cy2_l, cy2_r) = split_controls(&self.cy2)?;
        Ok((
            Self {
                w: w_l,
                dx: dx_l,
                dy: dy_l,
                dx1: dx1_l,
                dy1: dy1_l,
                dx2: dx2_l,
                dy2: dy2_l,
                speed: speed_l,
                speed1: speed1_l,
                speed2: speed2_l,
                cx2: cx2_l,
                cy2: cy2_l,
            },
            Self {
                w: w_r,
                dx: dx_r,
                dy: dy_r,
                dx1: dx1_r,
                dy1: dy1_r,
                dx2: dx2_r,
                dy2: dy2_r,
                speed: speed_r,
                speed1: speed1_r,
                speed2: speed2_r,
                cx2: cx2_r,
                cy2: cy2_r,
            },
        ))
    }
}

fn split_controls(controls: &[Q]) -> Result<(Vec<Q>, Vec<Q>), ApproximationRefusal> {
    split_bernstein_half(controls).map_err(|_| ApproximationRefusal::ArithmeticFailure)
}

fn control_range(controls: &[Q]) -> Range {
    Range {
        lo: controls
            .iter()
            .min()
            .expect("nonempty Bernstein net")
            .clone(),
        hi: controls
            .iter()
            .max()
            .expect("nonempty Bernstein net")
            .clone(),
    }
}

fn second_derivative_bounds(
    data: &SourceData,
    ranges: &DerivativeRanges,
) -> Result<Option<(Q, Q)>, ApproximationRefusal> {
    if !ranges.w.lo.is_positive() || !ranges.speed.lo.is_positive() {
        return Ok(None);
    }
    let (sqrt_lower, _) = sqrt_enclosure(&ranges.speed.lo, ENDPOINT_SQRT_BITS)
        .map_err(|_| ApproximationRefusal::ArithmeticFailure)?;
    if !sqrt_lower.is_positive() {
        return Ok(None);
    }
    let inv_sqrt = sqrt_lower.recip();
    let inv_s3 = &inv_sqrt / &ranges.speed.lo;
    let inv_s5 = &inv_s3 / &ranges.speed.lo;
    let w3 = ranges.w.lo.clone() * &ranges.w.lo * &ranges.w.lo;
    let curve_x = abs_upper(&ranges.cx2) / &w3;
    let curve_y = abs_upper(&ranges.cy2) / &w3;
    let inv2 = Q::new(BigInt::one(), BigInt::from(2));
    let inv4 = Q::new(BigInt::from(3), BigInt::from(4));
    let nx = normal_second_bound(
        &ranges.dy,
        &ranges.dy1,
        &ranges.dy2,
        &ranges.speed1,
        &ranges.speed2,
        &inv_sqrt,
        &inv_s3,
        &inv_s5,
        &inv2,
        &inv4,
    );
    let ny = normal_second_bound(
        &ranges.dx,
        &ranges.dx1,
        &ranges.dx2,
        &ranges.speed1,
        &ranges.speed2,
        &inv_sqrt,
        &inv_s3,
        &inv_s5,
        &inv2,
        &inv4,
    );
    Ok(Some((curve_x + &data.d * nx, curve_y + &data.d * ny)))
}

#[allow(clippy::too_many_arguments)]
fn normal_second_bound(
    d0: &Range,
    d1: &Range,
    d2: &Range,
    speed1: &Range,
    speed2: &Range,
    inv_sqrt: &Q,
    inv_s3: &Q,
    inv_s5: &Q,
    half: &Q,
    three_quarters: &Q,
) -> Q {
    abs_upper(d2) * inv_sqrt
        + abs_upper(d1) * abs_upper(speed1) * inv_s3
        + half * abs_upper(d0) * abs_upper(speed2) * inv_s3
        + three_quarters * abs_upper(d0) * abs_upper(speed1) * abs_upper(speed1) * inv_s5
}

fn endpoint(data: &SourceData, parameter: &Q) -> Result<Endpoint, ApproximationRefusal> {
    let x = evaluate(&data.x, parameter) / evaluate(&data.w, parameter);
    let y = evaluate(&data.y, parameter) / evaluate(&data.w, parameter);
    let dx = evaluate(&data.dx, parameter);
    let dy = evaluate(&data.dy, parameter);
    let speed = &dx * &dx + &dy * &dy;
    if speed.is_zero() {
        return Err(ApproximationRefusal::DegenerateHodograph);
    }
    let (_, sqrt_upper) = sqrt_enclosure(&speed, ENDPOINT_SQRT_BITS)
        .map_err(|_| ApproximationRefusal::ArithmeticFailure)?;
    let (sqrt_lower, _) = sqrt_enclosure(&speed, ENDPOINT_SQRT_BITS)
        .map_err(|_| ApproximationRefusal::ArithmeticFailure)?;
    if !sqrt_lower.is_positive() {
        return Err(ApproximationRefusal::UnresolvedSpeedBound);
    }
    let inverse_sqrt = Range {
        lo: sqrt_upper.recip(),
        hi: sqrt_lower.recip(),
    };
    let signed = &data.d * &data.side_sign;
    let px = Range::point(x).add(&Range::point(-(&signed * &dy)).mul(&inverse_sqrt));
    let py = Range::point(y).add(&Range::point(&signed * &dx).mul(&inverse_sqrt));
    let (grid_x, error_x) = quantize_interval(&px)?;
    let (grid_y, error_y) = quantize_interval(&py)?;
    Ok(Endpoint {
        grid_x,
        grid_y,
        error_x,
        error_y,
    })
}

fn approximation_span(
    request: &ApproximationRequest,
    start: &Q,
    end: &Q,
    first: &Endpoint,
    last: &Endpoint,
    error: Q,
) -> Result<ApproximationSpan, ApproximationRefusal> {
    let storage_denominator = BigInt::from(QUANTUM.denominator);
    let storage_numerator = BigInt::from(QUANTUM.numerator);
    let encode = |point: &Endpoint| -> Result<[i64; 4], ApproximationRefusal> {
        let x = &point.grid_x * &storage_numerator;
        let y = &point.grid_y * &storage_numerator;
        Ok([
            x.to_i64()
                .ok_or(ApproximationRefusal::CoefficientOverflow)?,
            y.to_i64()
                .ok_or(ApproximationRefusal::CoefficientOverflow)?,
            0,
            storage_denominator
                .to_i64()
                .ok_or(ApproximationRefusal::CoefficientOverflow)?,
        ])
    };
    let source_start = rational(request.interval[0])?;
    let source_width = rational(request.interval[1])? - &source_start;
    let local_start = &source_start + &source_width * start;
    let local_end = &source_start + source_width * end;
    Ok(ApproximationSpan {
        degree: 1,
        interval: [to_measure(&local_start)?, to_measure(&local_end)?],
        controls: vec![encode(first)?, encode(last)?],
        error_bound_mm: rounded_bound_to_measure(&error)?,
    })
}

impl Range {
    fn point(value: Q) -> Self {
        Self {
            lo: value.clone(),
            hi: value,
        }
    }
    fn add(&self, other: &Self) -> Self {
        Self {
            lo: &self.lo + &other.lo,
            hi: &self.hi + &other.hi,
        }
    }
    fn mul(&self, other: &Self) -> Self {
        let products = [
            &self.lo * &other.lo,
            &self.lo * &other.hi,
            &self.hi * &other.lo,
            &self.hi * &other.hi,
        ];
        Self {
            lo: products.iter().min().expect("four values").clone(),
            hi: products.iter().max().expect("four values").clone(),
        }
    }
    fn max_abs(&self) -> Q {
        self.lo.abs().max(self.hi.abs())
    }
}

fn abs_upper(range: &Range) -> Q {
    range.max_abs()
}

fn quantize_interval(value: &Range) -> Result<(BigInt, Q), ApproximationRefusal> {
    let quantum = rational(QUANTUM)?;
    let midpoint = (&value.lo + &value.hi) / BigInt::from(2);
    let scaled = midpoint / &quantum;
    let numerator = scaled.numer();
    let denominator = scaled.denom();
    let mut nearest = numerator / denominator;
    let remainder = numerator % denominator;
    if remainder.abs() * BigInt::from(2) >= *denominator {
        nearest += if numerator.is_negative() { -1 } else { 1 };
    }
    let candidate = &quantum * BigRational::from_integer(nearest.clone());
    let error = (&value.lo - &candidate)
        .abs()
        .max((&value.hi - &candidate).abs());
    Ok((nearest, error))
}

fn rational(value: RationalMeasure) -> Result<Q, ApproximationRefusal> {
    if value.denominator <= 0 {
        return Err(ApproximationRefusal::InvalidRequest);
    }
    Ok(Q::new(
        BigInt::from(value.numerator),
        BigInt::from(value.denominator),
    ))
}

fn to_measure(value: &Q) -> Result<RationalMeasure, ApproximationRefusal> {
    Ok(RationalMeasure {
        numerator: value
            .numer()
            .to_i128()
            .ok_or(ApproximationRefusal::CoefficientOverflow)?,
        denominator: value
            .denom()
            .to_i128()
            .ok_or(ApproximationRefusal::CoefficientOverflow)?,
    })
}

fn rounded_bound_to_measure(value: &Q) -> Result<RationalMeasure, ApproximationRefusal> {
    if value.is_negative() {
        return Err(ApproximationRefusal::ArithmeticFailure);
    }
    let quantum = rational(QUANTUM)?;
    let units = value / &quantum;
    let numerator = units.numer();
    let denominator = units.denom();
    let rounded_units = if numerator.is_zero() {
        BigInt::zero()
    } else {
        (numerator + denominator - BigInt::one()) / denominator
    };
    to_measure(&(&quantum * Q::from_integer(rounded_units)))
}

fn compare_measure(
    a: RationalMeasure,
    b: RationalMeasure,
) -> Result<Ordering, ApproximationRefusal> {
    let a = rational(a)?;
    let b = rational(b)?;
    Ok(a.cmp(&b))
}

fn map_refusal(error: OffsetRefusal) -> ApproximationRefusal {
    match error {
        OffsetRefusal::DegenerateHodograph => ApproximationRefusal::DegenerateHodograph,
        OffsetRefusal::StoredCoefficientOverflow => ApproximationRefusal::CoefficientOverflow,
        _ => ApproximationRefusal::InvalidRequest,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generic_parabola_gets_a_whole_domain_certified_polyline() {
        let request = ApproximationRequest {
            source: RationalBezierSpan {
                degree: 2,
                controls: vec![[0, 0, 0, 2], [1, 0, 0, 2], [2, 2, 0, 2]],
            },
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
                numerator: 1,
                denominator: 100,
            },
            max_deviation_mm: APPROX,
            max_depth: 16,
        };
        let result = approximate_planar_bezier(request).unwrap();
        assert!(result.spans.len() > 1);
        assert!(result.bound_mm.numerator > 0);
        assert!(compare_measure(result.bound_mm, APPROX).unwrap() != Ordering::Greater);
        assert!(result
            .spans
            .iter()
            .all(|span| span.degree == 1 && span.controls.iter().all(|point| point[3] > 0)));
        assert_eq!(result.spans.first().unwrap().interval[0].numerator, 0);
        assert_eq!(result.spans.last().unwrap().interval[1].numerator, 1);
    }

    #[test]
    fn endpoint_zero_hodograph_is_not_approximated() {
        let request = ApproximationRequest {
            source: RationalBezierSpan {
                degree: 2,
                controls: vec![[0, 0, 0, 1], [0, 0, 0, 1], [1, 0, 0, 1]],
            },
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
                numerator: 1,
                denominator: 100,
            },
            max_deviation_mm: APPROX,
            max_depth: 8,
        };
        assert_eq!(
            approximate_planar_bezier(request),
            Err(ApproximationRefusal::DegenerateHodograph)
        );
    }
}
