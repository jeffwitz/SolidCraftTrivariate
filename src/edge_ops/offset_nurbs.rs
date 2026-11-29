//! Planar offsets for clamped rational B-splines.
//!
//! The source is never tessellated. Exact knot insertion extracts its original
//! polynomial spans with a common homogeneous gauge; each span is then handled
//! by the exact offset constructor or by its certified rational-linear
//! approximation. This module does not construct or validate a solid.

use super::curves::RationalBezierSpan;
use super::offset::{
    offset_planar_bezier, OffsetCertificate, OffsetKind, OffsetRefusal, OffsetRequest, OffsetSide,
    OffsetSpan,
};
use super::offset_approx::{
    approximate_planar_bezier, ApproximationRefusal, ApproximationRequest, ApproximationSpan,
};
use super::RationalMeasure;
use crate::exact::nurbs::{extract_clamped_bezier, ExtractedBezierSpan, NurbsExtractionError};
use crate::tolerance::APPROX;
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{Signed, Zero};

type Q = BigRational;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NurbsOffsetRequest {
    pub source_id: String,
    pub degree: usize,
    pub knots: Vec<i64>,
    /// Positive-weight homogeneous planar controls `(xw, yw, w)`.
    pub controls: Vec<[i64; 3]>,
    pub side: OffsetSide,
    pub distance_mm: RationalMeasure,
    /// Defaults to the named `APPROX` tolerance. Larger values are not admitted
    /// by this bounded adapter.
    pub max_deviation_mm: Option<RationalMeasure>,
    pub max_depth: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NurbsOffsetSpan {
    pub source_span_index: usize,
    /// Original integer knot interval; no reparameterization is applied.
    pub source_interval: [i64; 2],
    pub offset_spans: Vec<OffsetSpan>,
    /// Per-output-span bound: `None` for exact output, `Some` for an
    /// approximation span, in the same order as `offset_spans`.
    pub span_error_bounds_mm: Vec<Option<RationalMeasure>>,
    pub kind: NurbsSpanKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NurbsSpanKind {
    Exact {
        certificate: OffsetCertificate,
    },
    CertifiedApproximation {
        bound_mm: RationalMeasure,
        method: String,
    },
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NurbsOffsetOutput {
    pub source_id: String,
    /// Ordered by original source knot interval.
    pub spans: Vec<NurbsOffsetSpan>,
    pub join_continuity: JoinContinuity,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JoinContinuity {
    /// Exact projective endpoint equality only; no C1 claim is made for the
    /// piecewise rational-linear approximation.
    ProjectiveC0,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NurbsOffsetRefusal {
    EmptySourceIdentity,
    InvalidDeviation,
    InvalidDistance,
    InvalidDepth,
    Extraction(NurbsExtractionError),
    DiscontinuousSourceJoin {
        left_span: usize,
        right_span: usize,
    },
    JunctionUnsupported {
        left_span: usize,
        right_span: usize,
    },
    DegenerateJoinTangent {
        left_span: usize,
        right_span: usize,
    },
    ExactOffset {
        source_span_index: usize,
        source_interval: [i64; 2],
        reason: OffsetRefusal,
    },
    Approximation {
        source_span_index: usize,
        source_interval: [i64; 2],
        reason: ApproximationRefusal,
    },
    OutputJoinMismatch {
        left_span: usize,
        right_span: usize,
    },
}

/// Offset a clamped planar NURBS curve while preserving its source-span
/// identity and original knot intervals. Join admission is exact: adjacent
/// source spans must have the same point and positively aligned tangent ray.
pub fn offset_planar_nurbs(
    request: NurbsOffsetRequest,
) -> Result<NurbsOffsetOutput, NurbsOffsetRefusal> {
    if request.source_id.trim().is_empty() {
        return Err(NurbsOffsetRefusal::EmptySourceIdentity);
    }
    let deviation = request.max_deviation_mm.unwrap_or_else(default_deviation);
    if !positive_measure(deviation) || compare_measure(deviation, APPROX).is_gt() {
        return Err(NurbsOffsetRefusal::InvalidDeviation);
    }
    if !positive_measure(request.distance_mm) {
        return Err(NurbsOffsetRefusal::InvalidDistance);
    }
    if request.max_depth == 0 {
        return Err(NurbsOffsetRefusal::InvalidDepth);
    }
    let source_spans = extract_clamped_bezier(request.degree, &request.knots, &request.controls)
        .map_err(NurbsOffsetRefusal::Extraction)?;
    certify_source_joins(&source_spans)?;
    let closed = match (source_spans.first(), source_spans.last()) {
        (Some(first), Some(last)) => match (first.controls.first(), last.controls.last()) {
            (Some(a), Some(b)) => same_point(a, b),
            _ => {
                return Err(NurbsOffsetRefusal::Extraction(
                    NurbsExtractionError::KnotInsertionFailure,
                ))
            }
        },
        _ => {
            return Err(NurbsOffsetRefusal::Extraction(
                NurbsExtractionError::EmptyDomain,
            ))
        }
    };
    if closed {
        certify_closed_source_join(&source_spans)?;
    }
    let mut spans = Vec::with_capacity(source_spans.len());
    for source in source_spans {
        spans.push(offset_source_span(&request, deviation, source)?);
    }
    certify_output_joins(&spans)?;
    if closed {
        certify_closed_output_join(&spans)?;
    }
    Ok(NurbsOffsetOutput {
        source_id: request.source_id,
        spans,
        join_continuity: JoinContinuity::ProjectiveC0,
    })
}

fn default_deviation() -> RationalMeasure {
    RationalMeasure {
        numerator: APPROX.numerator,
        denominator: APPROX.denominator,
    }
}

fn offset_source_span(
    request: &NurbsOffsetRequest,
    deviation: RationalMeasure,
    source: ExtractedBezierSpan,
) -> Result<NurbsOffsetSpan, NurbsOffsetRefusal> {
    let bezier = to_rational_span(&source)?;
    let interval = [measure(source.interval[0]), measure(source.interval[1])];
    let exact_request = OffsetRequest {
        source: bezier.clone(),
        interval,
        side: request.side,
        distance_mm: request.distance_mm,
    };
    match offset_planar_bezier(exact_request) {
        Ok(output) => {
            let OffsetKind::Exact { certificate } = output.kind;
            Ok(NurbsOffsetSpan {
                source_span_index: source.source_span_index,
                source_interval: source.interval,
                span_error_bounds_mm: vec![None; output.spans.len()],
                offset_spans: output.spans,
                kind: NurbsSpanKind::Exact { certificate },
            })
        }
        Err(OffsetRefusal::NormalLengthNotPolynomialSquare) => {
            let approx = approximate_planar_bezier(ApproximationRequest {
                source: bezier,
                interval,
                side: request.side,
                distance_mm: request.distance_mm,
                max_deviation_mm: deviation,
                max_depth: request.max_depth,
            })
            .map_err(|reason| NurbsOffsetRefusal::Approximation {
                source_span_index: source.source_span_index,
                source_interval: source.interval,
                reason,
            })?;
            Ok(NurbsOffsetSpan {
                source_span_index: source.source_span_index,
                source_interval: source.interval,
                span_error_bounds_mm: approx
                    .spans
                    .iter()
                    .map(|span| Some(span.error_bound_mm))
                    .collect(),
                offset_spans: approx.spans.into_iter().map(from_approximation).collect(),
                kind: NurbsSpanKind::CertifiedApproximation {
                    bound_mm: approx.bound_mm,
                    method: approx.method,
                },
            })
        }
        Err(reason) => Err(NurbsOffsetRefusal::ExactOffset {
            source_span_index: source.source_span_index,
            source_interval: source.interval,
            reason,
        }),
    }
}

fn to_rational_span(
    source: &ExtractedBezierSpan,
) -> Result<RationalBezierSpan, NurbsOffsetRefusal> {
    let controls = source
        .controls
        .iter()
        .map(|p| [i128::from(p[0]), i128::from(p[1]), 0, i128::from(p[2])])
        .collect();
    Ok(RationalBezierSpan {
        degree: source.controls.len() - 1,
        controls,
    })
}

fn from_approximation(span: ApproximationSpan) -> OffsetSpan {
    OffsetSpan {
        degree: span.degree,
        interval: span.interval,
        controls: span.controls,
    }
}

fn certify_source_joins(spans: &[ExtractedBezierSpan]) -> Result<(), NurbsOffsetRefusal> {
    for pair in spans.windows(2) {
        let left = pair[0].source_span_index;
        let right = pair[1].source_span_index;
        let Some(a) = pair[0].controls.last() else {
            return Err(NurbsOffsetRefusal::Extraction(
                NurbsExtractionError::KnotInsertionFailure,
            ));
        };
        let Some(b) = pair[1].controls.first() else {
            return Err(NurbsOffsetRefusal::Extraction(
                NurbsExtractionError::KnotInsertionFailure,
            ));
        };
        if !same_point(a, b) {
            return Err(NurbsOffsetRefusal::DiscontinuousSourceJoin {
                left_span: left,
                right_span: right,
            });
        }
        let tangent_left = end_tangent(&pair[0]);
        let tangent_right = start_tangent(&pair[1]);
        let Some((lx, ly)) = tangent_left else {
            return Err(NurbsOffsetRefusal::DegenerateJoinTangent {
                left_span: left,
                right_span: right,
            });
        };
        let Some((rx, ry)) = tangent_right else {
            return Err(NurbsOffsetRefusal::DegenerateJoinTangent {
                left_span: left,
                right_span: right,
            });
        };
        if !((&lx * &ry - &ly * &rx).is_zero() && (&lx * &rx + &ly * &ry).is_positive()) {
            return Err(NurbsOffsetRefusal::JunctionUnsupported {
                left_span: left,
                right_span: right,
            });
        }
    }
    Ok(())
}

fn certify_output_joins(spans: &[NurbsOffsetSpan]) -> Result<(), NurbsOffsetRefusal> {
    for pair in spans.windows(2) {
        let left = pair[0].source_span_index;
        let right = pair[1].source_span_index;
        let Some(a) = pair[0].offset_spans.last().and_then(|s| s.controls.last()) else {
            return Err(NurbsOffsetRefusal::OutputJoinMismatch {
                left_span: left,
                right_span: right,
            });
        };
        let Some(b) = pair[1]
            .offset_spans
            .first()
            .and_then(|s| s.controls.first())
        else {
            return Err(NurbsOffsetRefusal::OutputJoinMismatch {
                left_span: left,
                right_span: right,
            });
        };
        if !same_point4(a, b) {
            return Err(NurbsOffsetRefusal::OutputJoinMismatch {
                left_span: left,
                right_span: right,
            });
        }
    }
    Ok(())
}

fn certify_closed_source_join(spans: &[ExtractedBezierSpan]) -> Result<(), NurbsOffsetRefusal> {
    let first = spans
        .first()
        .ok_or(NurbsOffsetRefusal::EmptySourceIdentity)?;
    let last = spans
        .last()
        .ok_or(NurbsOffsetRefusal::EmptySourceIdentity)?;
    let first_tangent = start_tangent(first);
    let last_tangent = end_tangent(last);
    let (Some((ax, ay)), Some((bx, by))) = (last_tangent, first_tangent) else {
        return Err(NurbsOffsetRefusal::DegenerateJoinTangent {
            left_span: last.source_span_index,
            right_span: first.source_span_index,
        });
    };
    if !((&ax * &by - &ay * &bx).is_zero() && (&ax * &bx + &ay * &by).is_positive()) {
        return Err(NurbsOffsetRefusal::JunctionUnsupported {
            left_span: last.source_span_index,
            right_span: first.source_span_index,
        });
    }
    Ok(())
}

fn certify_closed_output_join(spans: &[NurbsOffsetSpan]) -> Result<(), NurbsOffsetRefusal> {
    let first = spans
        .first()
        .ok_or(NurbsOffsetRefusal::EmptySourceIdentity)?;
    let last = spans
        .last()
        .ok_or(NurbsOffsetRefusal::EmptySourceIdentity)?;
    let a = last
        .offset_spans
        .last()
        .and_then(|span| span.controls.last());
    let b = first
        .offset_spans
        .first()
        .and_then(|span| span.controls.first());
    if !a.zip(b).is_some_and(|(a, b)| same_point4(a, b)) {
        return Err(NurbsOffsetRefusal::OutputJoinMismatch {
            left_span: last.source_span_index,
            right_span: first.source_span_index,
        });
    }
    Ok(())
}

fn same_point(a: &[i64; 3], b: &[i64; 3]) -> bool {
    BigInt::from(a[0]) * BigInt::from(b[2]) == BigInt::from(b[0]) * BigInt::from(a[2])
        && BigInt::from(a[1]) * BigInt::from(b[2]) == BigInt::from(b[1]) * BigInt::from(a[2])
}

fn same_point4(a: &[i64; 4], b: &[i64; 4]) -> bool {
    (0..3).all(|axis| {
        BigInt::from(a[axis]) * BigInt::from(b[3]) == BigInt::from(b[axis]) * BigInt::from(a[3])
    })
}

fn start_tangent(span: &ExtractedBezierSpan) -> Option<(Q, Q)> {
    tangent(span.controls.first()?, span.controls.get(1)?, true)
}

fn end_tangent(span: &ExtractedBezierSpan) -> Option<(Q, Q)> {
    tangent(
        span.controls.last()?,
        span.controls.get(span.controls.len().checked_sub(2)?)?,
        false,
    )
}

fn tangent(point: &[i64; 3], neighbor: &[i64; 3], start: bool) -> Option<(Q, Q)> {
    let weight = BigInt::from(point[2]);
    let other_weight = BigInt::from(neighbor[2]);
    let sign = if start { 1_i32 } else { -1_i32 };
    let dx = (BigInt::from(neighbor[0]) * &weight - BigInt::from(point[0]) * &other_weight) * sign;
    let dy = (BigInt::from(neighbor[1]) * &weight - BigInt::from(point[1]) * &other_weight) * sign;
    if dx.is_zero() && dy.is_zero() {
        return None;
    }
    Some((Q::from_integer(dx), Q::from_integer(dy)))
}

fn measure(value: i64) -> RationalMeasure {
    RationalMeasure {
        numerator: i128::from(value),
        denominator: 1,
    }
}

fn positive_measure(value: RationalMeasure) -> bool {
    value.denominator > 0 && value.numerator > 0
}

fn compare_measure(a: RationalMeasure, b: RationalMeasure) -> std::cmp::Ordering {
    (BigInt::from(a.numerator) * BigInt::from(b.denominator))
        .cmp(&(BigInt::from(b.numerator) * BigInt::from(a.denominator)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request(degree: usize, knots: Vec<i64>, controls: Vec<[i64; 3]>) -> NurbsOffsetRequest {
        NurbsOffsetRequest {
            source_id: "curve-A".to_owned(),
            degree,
            knots,
            controls,
            side: OffsetSide::Left,
            distance_mm: RationalMeasure {
                numerator: 1,
                denominator: 10,
            },
            max_deviation_mm: None,
            max_depth: 16,
        }
    }

    #[test]
    fn exact_multispan_line_preserves_original_intervals_and_identity() {
        let output = offset_planar_nurbs(request(
            1,
            vec![0, 0, 1, 2, 2],
            vec![[0, 0, 1], [1, 0, 1], [2, 0, 1]],
        ))
        .unwrap();
        assert_eq!(output.source_id, "curve-A");
        assert_eq!(output.join_continuity, JoinContinuity::ProjectiveC0);
        assert_eq!(output.spans.len(), 2);
        assert_eq!(output.spans[0].source_span_index, 0);
        assert_eq!(output.spans[0].source_interval, [0, 1]);
        assert_eq!(output.spans[1].source_interval, [1, 2]);
        assert!(output
            .spans
            .iter()
            .all(|span| matches!(span.kind, NurbsSpanKind::Exact { .. })));
    }

    #[test]
    fn rational_circular_nurbs_offset_remains_exact_and_curved() {
        let output = offset_planar_nurbs(request(
            2,
            vec![0, 0, 0, 1, 1, 1],
            vec![[1, 0, 1], [3, 4, 3], [-7, 24, 25]],
        ))
        .unwrap();
        assert_eq!(output.spans.len(), 1);
        assert!(matches!(output.spans[0].kind, NurbsSpanKind::Exact { .. }));
        assert!(output.spans[0]
            .offset_spans
            .iter()
            .any(|span| span.degree > 1));
    }

    #[test]
    fn generic_bezier_nurbs_uses_certified_rational_linear_spans() {
        let output = offset_planar_nurbs(request(
            2,
            vec![0, 0, 0, 1, 1, 1],
            vec![[0, 0, 1], [1, 0, 1], [2, 2, 1]],
        ))
        .unwrap();
        assert_eq!(output.spans.len(), 1);
        assert!(matches!(
            output.spans[0].kind,
            NurbsSpanKind::CertifiedApproximation { .. }
        ));
        assert!(output.spans[0]
            .offset_spans
            .iter()
            .all(|span| span.degree == 1));
        assert!(output.spans[0]
            .span_error_bounds_mm
            .iter()
            .all(Option::is_some));
    }

    #[test]
    fn c0_kink_without_a_junction_certificate_is_refused() {
        let result = offset_planar_nurbs(request(
            1,
            vec![0, 0, 1, 1, 2, 2],
            vec![[0, 0, 1], [1, 0, 1], [1, 0, 1], [1, 1, 1]],
        ));
        assert!(matches!(
            result,
            Err(NurbsOffsetRefusal::JunctionUnsupported {
                left_span: 0,
                right_span: 1
            })
        ));
    }
}
