//! Exact extraction of clamped rational B-spline spans.
//!
//! Input knots and homogeneous controls are quantized integers. Knot insertion
//! is performed over exact rationals; each extracted Bezier span retains its
//! original source index and knot interval.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};

type Q = BigRational;
type HPoint = [Q; 3];

const MIN_DEGREE: usize = 1;
const MAX_DEGREE: usize = 16;
const MAX_INPUT_CONTROLS: usize = 1024;
const MAX_REFINED_CONTROLS: usize = 4096;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExtractedBezierSpan {
    /// Zero-based ordinal among the source curve's nonzero knot spans.
    pub source_span_index: usize,
    pub interval: [i64; 2],
    /// Positive-weight homogeneous controls `(xw, yw, w)` in one primitive gauge.
    pub controls: Vec<[i64; 3]>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NurbsExtractionError {
    UnsupportedDegree,
    KnotControlCountMismatch,
    DecreasingKnots,
    ExcessiveMultiplicity,
    NotClamped,
    EmptyDomain,
    NonPositiveWeight,
    BudgetExceeded,
    KnotInsertionFailure,
    CoefficientOverflow,
}

/// Extract all nonzero Bezier spans of a clamped rational B-spline exactly.
///
/// Degree is bounded to 1..=16. Every input control weight must be positive.
/// The returned controls are exact on the integer-quantized input; values that
/// cannot be represented in the public i64 gauge are refused.
pub fn extract_clamped_bezier(
    degree: usize,
    knots: &[i64],
    controls: &[[i64; 3]],
) -> Result<Vec<ExtractedBezierSpan>, NurbsExtractionError> {
    validate_input(degree, knots, controls)?;
    let last = controls.len() - 1;
    let start = knots[degree];
    let end = knots[last + 1];
    let source_intervals: Vec<[i64; 2]> = (degree..=last)
        .filter_map(|i| (knots[i] < knots[i + 1]).then_some([knots[i], knots[i + 1]]))
        .collect();
    let mut refined_knots = knots.to_vec();
    let mut refined_controls: Vec<HPoint> = controls.iter().map(to_rational).collect();
    let internal: Vec<i64> = knots[degree + 1..=last]
        .iter()
        .copied()
        .filter(|&u| start < u && u < end)
        .collect();
    for value in internal {
        while refined_knots.iter().filter(|&&k| k == value).count() < degree {
            (refined_knots, refined_controls) =
                insert_knot(degree, &refined_knots, &refined_controls, value)?;
            if refined_controls.len() > MAX_REFINED_CONTROLS {
                return Err(NurbsExtractionError::BudgetExceeded);
            }
        }
    }
    let raw_spans: Vec<(usize, [i64; 2], Vec<HPoint>)> = source_intervals
        .into_iter()
        .enumerate()
        .map(|(source_span_index, interval)| {
            let span = (degree..refined_controls.len())
                .find(|&i| refined_knots[i] == interval[0] && refined_knots[i + 1] == interval[1])
                .ok_or(NurbsExtractionError::KnotInsertionFailure)?;
            let bezier = &refined_controls[span - degree..=span];
            if bezier.iter().any(|p| !p[2].is_positive()) {
                return Err(NurbsExtractionError::NonPositiveWeight);
            }
            Ok((source_span_index, interval, bezier.to_vec()))
        })
        .collect::<Result<_, _>>()?;
    let all_controls: Vec<HPoint> = raw_spans
        .iter()
        .flat_map(|(_, _, controls)| controls.iter().cloned())
        .collect();
    let normalized = normalize(&all_controls)?;
    let mut offset = 0;
    raw_spans
        .into_iter()
        .map(|(source_span_index, interval, controls)| {
            let end = offset + controls.len();
            let span_controls = normalized[offset..end].to_vec();
            offset = end;
            Ok(ExtractedBezierSpan {
                source_span_index,
                interval,
                controls: span_controls,
            })
        })
        .collect()
}

/// Make endpoint weights identical without changing a curve or its parameter.
/// Each homogeneous span is multiplied by the positive linear polynomial
/// `(1-t)/w_start + t/w_end`, then all spans share one integer gauge.
/// This raises each degree by one. It is not a reparameterization or a fit.
pub fn align_endpoint_weights(
    spans: &[ExtractedBezierSpan],
) -> Result<Vec<ExtractedBezierSpan>, NurbsExtractionError> {
    if spans.is_empty() {
        return Err(NurbsExtractionError::EmptyDomain);
    }
    let count = spans.iter().try_fold(0_usize, |sum, span| {
        sum.checked_add(span.controls.len())
            .and_then(|v| v.checked_add(1))
            .ok_or(NurbsExtractionError::BudgetExceeded)
    })?;
    if count > MAX_REFINED_CONTROLS {
        return Err(NurbsExtractionError::BudgetExceeded);
    }
    let mut raw = Vec::with_capacity(count);
    for span in spans {
        let n = span.controls.len();
        if !(2..=MAX_DEGREE + 1).contains(&n) {
            return Err(NurbsExtractionError::UnsupportedDegree);
        }
        if span.controls.iter().any(|p| p[2] <= 0) {
            return Err(NurbsExtractionError::NonPositiveWeight);
        }
        let first = Q::new(BigInt::one(), BigInt::from(span.controls[0][2]));
        let last = Q::new(BigInt::one(), BigInt::from(span.controls[n - 1][2]));
        for i in 0..=n {
            raw.push(std::array::from_fn(|axis| {
                let mut value = Q::zero();
                if i < n {
                    value += Q::from_integer(BigInt::from(span.controls[i][axis]))
                        * &first
                        * Q::new(BigInt::from(n - i), BigInt::from(n));
                }
                if i > 0 {
                    value += Q::from_integer(BigInt::from(span.controls[i - 1][axis]))
                        * &last
                        * Q::new(BigInt::from(i), BigInt::from(n));
                }
                value
            }));
        }
    }
    let stored = normalize(&raw)?;
    let mut cursor = 0;
    Ok(spans
        .iter()
        .map(|source| {
            let end = cursor + source.controls.len() + 1;
            let result = ExtractedBezierSpan {
                source_span_index: source.source_span_index,
                interval: source.interval,
                controls: stored[cursor..end].to_vec(),
            };
            cursor = end;
            result
        })
        .collect())
}

fn validate_input(
    degree: usize,
    knots: &[i64],
    controls: &[[i64; 3]],
) -> Result<(), NurbsExtractionError> {
    if !(MIN_DEGREE..=MAX_DEGREE).contains(&degree) {
        return Err(NurbsExtractionError::UnsupportedDegree);
    }
    if controls.len() < degree + 1 || knots.len() != controls.len() + degree + 1 {
        return Err(NurbsExtractionError::KnotControlCountMismatch);
    }
    if controls.len() > MAX_INPUT_CONTROLS {
        return Err(NurbsExtractionError::BudgetExceeded);
    }
    if knots.windows(2).any(|pair| pair[0] > pair[1]) {
        return Err(NurbsExtractionError::DecreasingKnots);
    }
    let mut run_start = 0;
    while run_start < knots.len() {
        let mut run_end = run_start + 1;
        while run_end < knots.len() && knots[run_end] == knots[run_start] {
            run_end += 1;
        }
        if run_end - run_start > degree + 1 {
            return Err(NurbsExtractionError::ExcessiveMultiplicity);
        }
        run_start = run_end;
    }
    let last = controls.len() - 1;
    let start = knots[degree];
    let end = knots[last + 1];
    if start >= end {
        return Err(NurbsExtractionError::EmptyDomain);
    }
    if knots[..=degree].iter().any(|&k| k != start)
        || knots[knots.len() - degree - 1..].iter().any(|&k| k != end)
    {
        return Err(NurbsExtractionError::NotClamped);
    }
    if controls.iter().any(|p| p[2] <= 0) {
        return Err(NurbsExtractionError::NonPositiveWeight);
    }
    Ok(())
}

fn to_rational(point: &[i64; 3]) -> HPoint {
    point.map(|value| Q::from_integer(BigInt::from(value)))
}

fn insert_knot(
    degree: usize,
    knots: &[i64],
    controls: &[HPoint],
    value: i64,
) -> Result<(Vec<i64>, Vec<HPoint>), NurbsExtractionError> {
    let last = controls
        .len()
        .checked_sub(1)
        .ok_or(NurbsExtractionError::KnotInsertionFailure)?;
    let multiplicity = knots.iter().filter(|&&k| k == value).count();
    if multiplicity >= degree {
        return Err(NurbsExtractionError::ExcessiveMultiplicity);
    }
    let span = (degree..=last)
        .find(|&i| knots[i] <= value && value < knots[i + 1])
        .ok_or(NurbsExtractionError::KnotInsertionFailure)?;
    let mut next = vec![[Q::zero(), Q::zero(), Q::zero()]; controls.len() + 1];
    let unchanged = span - degree + 1;
    next[..unchanged].clone_from_slice(&controls[..unchanged]);
    let blend_start = span - degree + 1;
    let blend_end = span - multiplicity;
    if blend_start <= blend_end {
        for i in blend_start..=blend_end {
            let denominator = i128::from(knots[i + degree]) - i128::from(knots[i]);
            let numerator = i128::from(value) - i128::from(knots[i]);
            if denominator <= 0 || numerator < 0 || numerator > denominator {
                return Err(NurbsExtractionError::KnotInsertionFailure);
            }
            let alpha = Q::new(BigInt::from(numerator), BigInt::from(denominator));
            let complement = Q::one() - &alpha;
            for axis in 0..3 {
                next[i][axis] = &controls[i][axis] * &alpha + &controls[i - 1][axis] * &complement;
            }
        }
    }
    let shifted = span - multiplicity + 1;
    next[shifted..last + 2].clone_from_slice(&controls[shifted - 1..=last]);
    let mut next_knots = knots.to_vec();
    next_knots.insert(span + 1, value);
    Ok((next_knots, next))
}

fn normalize(controls: &[HPoint]) -> Result<Vec<[i64; 3]>, NurbsExtractionError> {
    let common_denominator = controls.iter().flatten().fold(BigInt::one(), |acc, value| {
        (&acc / acc.gcd(value.denom())) * value.denom()
    });
    let integers: Vec<[BigInt; 3]> = controls
        .iter()
        .map(|point| {
            std::array::from_fn(|axis| {
                point[axis].numer() * (&common_denominator / point[axis].denom())
            })
        })
        .collect();
    let divisor = integers
        .iter()
        .flatten()
        .fold(BigInt::zero(), |gcd, value| gcd.gcd(value));
    if divisor.is_zero() {
        return Err(NurbsExtractionError::KnotInsertionFailure);
    }
    integers
        .into_iter()
        .map(|point| {
            let mut result = [0_i64; 3];
            for axis in 0..3 {
                result[axis] = (&point[axis] / &divisor)
                    .to_i64()
                    .ok_or(NurbsExtractionError::CoefficientOverflow)?;
            }
            if result[2] <= 0 {
                return Err(NurbsExtractionError::NonPositiveWeight);
            }
            Ok(result)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extracted_join_uses_one_exact_homogeneous_gauge() {
        let spans = extract_clamped_bezier(
            2,
            &[0, 0, 0, 1, 2, 2, 2],
            &[[0, 0, 1], [1, 1, 1], [2, 0, 1], [3, -1, 1]],
        )
        .unwrap();
        assert_eq!(spans.len(), 2);
        assert_eq!(spans[0].source_span_index, 0);
        assert_eq!(spans[1].source_span_index, 1);
        assert_eq!(spans[0].interval, [0, 1]);
        assert_eq!(spans[1].interval, [1, 2]);
        assert_eq!(spans[0].controls.last(), spans[1].controls.first());
    }

    #[test]
    fn degree_five_nonuniform_spline_extraction_matches_de_boor_at_rational_stations() {
        let knots = [0, 0, 0, 0, 0, 0, 1, 2, 2, 2, 2, 2, 2];
        let controls = [
            [0, 0, 1],
            [1, 2, 1],
            [4, -1, 1],
            [9, 3, 1],
            [16, 0, 1],
            [25, 2, 1],
            [36, -2, 1],
        ];
        let spans = extract_clamped_bezier(5, &knots, &controls).unwrap();
        assert_eq!(spans.len(), 2);
        for u in [Q::new(1.into(), 2.into()), Q::new(3.into(), 2.into())] {
            let span_index = usize::from(u > Q::one());
            let source = &spans[span_index];
            let local = &u - Q::from_integer(BigInt::from(source.interval[0]));
            let local =
                local / Q::from_integer(BigInt::from(source.interval[1] - source.interval[0]));
            let actual = evaluate_bezier(&source.controls, &local);
            let expected = evaluate_de_boor(5, &knots, &controls, &u);
            assert_eq!(
                actual[0].clone() / &actual[2],
                expected[0].clone() / &expected[2]
            );
            assert_eq!(
                actual[1].clone() / &actual[2],
                expected[1].clone() / &expected[2]
            );
        }
    }

    #[test]
    fn internal_degree_plus_one_multiplicity_keeps_disjoint_spans() {
        let spans = extract_clamped_bezier(
            1,
            &[0, 0, 1, 1, 2, 2],
            &[[0, 0, 1], [1, 0, 1], [1, 1, 1], [2, 1, 1]],
        )
        .unwrap();
        assert_eq!(spans.len(), 2);
        assert_ne!(spans[0].controls.last(), spans[1].controls.first());
    }

    #[test]
    fn malformed_clamp_is_typed_refusal() {
        assert_eq!(
            extract_clamped_bezier(1, &[0, 1, 2, 3, 3], &[[0, 0, 1], [1, 0, 1], [2, 0, 1]]),
            Err(NurbsExtractionError::NotClamped)
        );
    }

    #[test]
    fn endpoint_gauge_alignment_preserves_closed_circle_pointwise() {
        let knots = [0, 0, 0, 1, 1, 3, 3, 7, 7, 10, 10, 10];
        let controls = [
            [1, 0, 1],
            [1, 1, 1],
            [0, 2, 2],
            [-2, 2, 2],
            [-4, 0, 4],
            [-4, -4, 4],
            [0, -8, 8],
            [8, -8, 8],
            [16, 0, 16],
        ];
        let source = extract_clamped_bezier(2, &knots, &controls).unwrap();
        let aligned = align_endpoint_weights(&source).unwrap();
        for i in 0..aligned.len() {
            assert_eq!(
                aligned[i].controls.last(),
                aligned[(i + 1) % aligned.len()].controls.first()
            );
            assert_eq!(aligned[i].interval, source[i].interval);
            for station in 0..=8 {
                let t = Q::new(station.into(), 8.into());
                let a = evaluate_bezier(&source[i].controls, &t);
                let b = evaluate_bezier(&aligned[i].controls, &t);
                assert_eq!(&a[0] * &b[2], &b[0] * &a[2]);
                assert_eq!(&a[1] * &b[2], &b[1] * &a[2]);
            }
        }
    }

    fn evaluate_bezier(controls: &[[i64; 3]], t: &Q) -> [Q; 3] {
        let n = controls.len() - 1;
        controls.iter().enumerate().fold(
            [Q::zero(), Q::zero(), Q::zero()],
            |mut sum, (i, point)| {
                let basis = Q::from_integer(binomial(n, i))
                    * t.pow(i as i32)
                    * (Q::one() - t).pow((n - i) as i32);
                for axis in 0..3 {
                    sum[axis] += &basis * BigInt::from(point[axis]);
                }
                sum
            },
        )
    }

    fn evaluate_de_boor(degree: usize, knots: &[i64], controls: &[[i64; 3]], u: &Q) -> [Q; 3] {
        let last = controls.len() - 1;
        let span = (degree..=last)
            .find(|&i| {
                Q::from_integer(BigInt::from(knots[i])) <= *u
                    && *u < Q::from_integer(BigInt::from(knots[i + 1]))
            })
            .unwrap_or(last);
        let mut row: Vec<[Q; 3]> = controls[span - degree..=span]
            .iter()
            .map(to_rational)
            .collect();
        for level in 1..=degree {
            for j in (level..=degree).rev() {
                let i = span - degree + j;
                let left = Q::from_integer(BigInt::from(knots[i]));
                let right = Q::from_integer(BigInt::from(knots[i + degree + 1 - level]));
                let alpha = (u - left) / (right - Q::from_integer(BigInt::from(knots[i])));
                for axis in 0..3 {
                    row[j][axis] = &row[j - 1][axis] * (Q::one() - &alpha) + &row[j][axis] * &alpha;
                }
            }
        }
        row[degree].clone()
    }

    fn binomial(n: usize, k: usize) -> BigInt {
        let k = k.min(n - k);
        (1..=k).fold(BigInt::one(), |value, i| {
            value * BigInt::from(n + 1 - i) / BigInt::from(i)
        })
    }
}
