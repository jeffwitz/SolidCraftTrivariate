//! Relative rounding and exact boundary certificates for planar rational sections.

use crate::curved_skeleton::{self, Loop, Operation, Sketch};
use crate::exact::bezier;
use crate::exact::polynomial;
use crate::exact::polynomial::StrictPositivityCertificate;
use crate::exact::tensor_jacobian::planar_orientation::{
    certify_positive_orientation, PlanarOrientationError,
};
use crate::tolerance::ROUNDED_PLANAR_RELATIVE;
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

type Q = BigRational;
const MAX_DYADIC_EXPONENT: u32 = 4096;
const ROUNDING_SAFETY_DIVISOR: i64 = 8;
const MAX_ARC_CONTROLS: usize = 6;
const MAX_CIRCLE_BOUND_SUBDIVISION_DEPTH: usize = 10;
const MAX_CIRCLE_BOUND_PROOF_NODES: usize = 1023;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) enum RoundedBoundaryError {
    InvalidLocalSize,
    InvalidControlNet,
    InvalidCircle,
    NonPositivePatch,
    ProofBudgetExceeded,
    BoundaryNotCertified(&'static str),
    DeviationExceeded,
    GridExponentOutOfRange,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct DyadicGrid {
    pub exponent: i32,
    pub step: Q,
    pub allowed_deviation: Q,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct CircleArcCertificate {
    /// Uniform parameterwise distance from the input rational arc.
    pub input_deviation_upper: Q,
    /// Radial distance of the rounded curve from the intended circle.
    pub circle_deviation_upper: Q,
    /// Squared endpoint movements, retained exactly for audit.
    pub endpoint_deviation_squared: [Q; 2],
    pub grid: DyadicGrid,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct RegionBoundaryCertificate {
    pub contour_count: usize,
    pub refined_span_counts: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct RoundedRegionCandidate {
    pub outer: Loop,
    pub holes: Vec<Loop>,
    pub grid: DyadicGrid,
    pub boundary: RegionBoundaryCertificate,
}

/// Choose the largest power-of-two step no greater than the approved relative
/// displacement budget. Each rounded x/y pair then moves by less than `step`.
pub(crate) fn relative_dyadic_grid(local_size: &Q) -> Result<DyadicGrid, RoundedBoundaryError> {
    if !local_size.is_positive() {
        return Err(RoundedBoundaryError::InvalidLocalSize);
    }
    let allowed_deviation = local_size
        * Q::new(
            BigInt::from(ROUNDED_PLANAR_RELATIVE.numerator),
            BigInt::from(ROUNDED_PLANAR_RELATIVE.denominator),
        );
    let grid_limit = &allowed_deviation / BigInt::from(ROUNDING_SAFETY_DIVISOR);
    let numerator_bits = i64::try_from(grid_limit.numer().magnitude().bits())
        .map_err(|_| RoundedBoundaryError::GridExponentOutOfRange)?;
    let denominator_bits = i64::try_from(grid_limit.denom().magnitude().bits())
        .map_err(|_| RoundedBoundaryError::GridExponentOutOfRange)?;
    let mut exponent = numerator_bits
        .checked_sub(denominator_bits)
        .ok_or(RoundedBoundaryError::GridExponentOutOfRange)?;
    let mut step = power_of_two(exponent)?;
    if step > grid_limit {
        exponent -= 1;
        step = power_of_two(exponent)?;
    }
    let exponent =
        i32::try_from(exponent).map_err(|_| RoundedBoundaryError::GridExponentOutOfRange)?;
    if exponent.unsigned_abs() > MAX_DYADIC_EXPONENT {
        return Err(RoundedBoundaryError::GridExponentOutOfRange);
    }
    Ok(DyadicGrid {
        exponent,
        step,
        allowed_deviation,
    })
}

fn power_of_two(exponent: i64) -> Result<Q, RoundedBoundaryError> {
    let shift = usize::try_from(exponent.unsigned_abs())
        .map_err(|_| RoundedBoundaryError::GridExponentOutOfRange)?;
    if shift > MAX_DYADIC_EXPONENT as usize {
        return Err(RoundedBoundaryError::GridExponentOutOfRange);
    }
    let power = BigInt::one() << shift;
    Ok(if exponent >= 0 {
        Q::from_integer(power)
    } else {
        Q::new(BigInt::one(), power)
    })
}

/// Round Euclidean control coordinates on a scale-relative dyadic grid while
/// preserving the positive rational weights and the original parameterization.
pub(crate) fn round_planar_controls(
    controls: &[[Q; 3]],
    local_size: &Q,
) -> Result<(Vec<[Q; 3]>, DyadicGrid), RoundedBoundaryError> {
    if !(2..=MAX_ARC_CONTROLS).contains(&controls.len())
        || controls.iter().any(|control| !control[2].is_positive())
    {
        return Err(RoundedBoundaryError::InvalidControlNet);
    }
    let grid = relative_dyadic_grid(local_size)?;
    let rounded = controls
        .iter()
        .map(|control| {
            let x = round_to_grid(&(&control[0] / &control[2]), &grid.step);
            let y = round_to_grid(&(&control[1] / &control[2]), &grid.step);
            [&x * &control[2], &y * &control[2], control[2].clone()]
        })
        .collect();
    Ok((rounded, grid))
}

fn round_to_grid(value: &Q, step: &Q) -> Q {
    let units = value / step;
    let lower = units.numer().div_floor(units.denom());
    let remainder = &units - Q::from_integer(lower.clone());
    let twice_remainder = &remainder * BigInt::from(2);
    let rounded = match twice_remainder.cmp(&Q::one()) {
        std::cmp::Ordering::Less => lower,
        std::cmp::Ordering::Greater => lower + BigInt::one(),
        std::cmp::Ordering::Equal if lower.is_even() => lower,
        std::cmp::Ordering::Equal => lower + BigInt::one(),
    };
    Q::from_integer(rounded) * step
}

/// Round every contour on one relative grid, then certify orientation,
/// simplicity, separation and material nesting on the rounded result.
pub(crate) fn round_and_certify_region(
    outer: &Loop,
    holes: &[Loop],
    local_size: &Q,
) -> Result<RoundedRegionCandidate, RoundedBoundaryError> {
    let grid = relative_dyadic_grid(local_size)?;
    let outer = round_loop(outer, local_size)?;
    let holes = holes
        .iter()
        .map(|hole| round_loop(hole, local_size))
        .collect::<Result<Vec<_>, _>>()?;
    let boundary = certify_region_boundaries(outer.clone(), holes.clone())?;
    Ok(RoundedRegionCandidate {
        outer,
        holes,
        grid,
        boundary,
    })
}

fn round_loop(contour: &Loop, local_size: &Q) -> Result<Loop, RoundedBoundaryError> {
    let mut rounded = contour.clone();
    for (source, candidate) in contour.spans.iter().zip(&mut rounded.spans) {
        candidate.controls = round_planar_controls(&source.controls, local_size)?.0;
    }
    Ok(rounded)
}

/// Round a rational arc and certify both parameterwise movement and radial
/// distance to its ideal circle. Equal positive weights preserve the rational
/// Bernstein basis, so the control-point displacement bounds the whole arc.
pub(crate) fn round_circular_arc(
    source: &[[Q; 3]],
    center: &[Q; 2],
    radius: &Q,
    local_size: &Q,
) -> Result<(Vec<[Q; 3]>, CircleArcCertificate), RoundedBoundaryError> {
    if radius <= &Q::zero() || source.len() < 2 {
        return Err(RoundedBoundaryError::InvalidCircle);
    }
    if source.iter().any(|control| !control[2].is_positive()) {
        return Err(RoundedBoundaryError::InvalidControlNet);
    }
    let (rounded, grid) = round_planar_controls(source, local_size)?;
    let tolerance_squared = &grid.allowed_deviation * &grid.allowed_deviation;
    let mut max_control_displacement_squared = Q::zero();
    for (before, after) in source.iter().zip(&rounded) {
        let before = [&before[0] / &before[2], &before[1] / &before[2]];
        let after = [&after[0] / &after[2], &after[1] / &after[2]];
        let dx = &after[0] - &before[0];
        let dy = &after[1] - &before[1];
        max_control_displacement_squared =
            max_control_displacement_squared.max(&dx * &dx + &dy * &dy);
    }
    if max_control_displacement_squared > tolerance_squared {
        return Err(RoundedBoundaryError::DeviationExceeded);
    }
    for endpoint in [rounded.first(), rounded.last()] {
        let endpoint = endpoint.ok_or(RoundedBoundaryError::InvalidControlNet)?;
        let x = &endpoint[0] / &endpoint[2] - &center[0];
        let y = &endpoint[1] / &endpoint[2] - &center[1];
        if !radius_contains_distance_squared(&(&x * &x + &y * &y), radius, &grid.allowed_deviation)
        {
            return Err(RoundedBoundaryError::DeviationExceeded);
        }
    }
    let circle_deviation_upper =
        circle_radial_bound_with_subdivision(&rounded, center, radius, &grid.allowed_deviation)?;
    if circle_deviation_upper > grid.allowed_deviation {
        return Err(RoundedBoundaryError::DeviationExceeded);
    }
    let endpoint_deviation_squared = std::array::from_fn(|end| {
        let index = if end == 0 { 0 } else { source.len() - 1 };
        let old = [
            &source[index][0] / &source[index][2],
            &source[index][1] / &source[index][2],
        ];
        let new = [
            &rounded[index][0] / &rounded[index][2],
            &rounded[index][1] / &rounded[index][2],
        ];
        let dx = &new[0] - &old[0];
        let dy = &new[1] - &old[1];
        &dx * &dx + &dy * &dy
    });
    if endpoint_deviation_squared
        .iter()
        .any(|distance| distance > &tolerance_squared)
    {
        return Err(RoundedBoundaryError::DeviationExceeded);
    }
    Ok((
        rounded,
        CircleArcCertificate {
            input_deviation_upper: grid.step.clone(),
            circle_deviation_upper,
            endpoint_deviation_squared,
            grid,
        },
    ))
}

fn radius_contains_distance_squared(distance_squared: &Q, radius: &Q, tolerance: &Q) -> bool {
    let lower_radius = (radius - tolerance).max(Q::zero());
    let upper_radius = radius + tolerance;
    let lower_squared = &lower_radius * &lower_radius;
    let upper_squared = &upper_radius * &upper_radius;
    distance_squared >= &lower_squared && distance_squared <= &upper_squared
}

fn circle_radial_bound(
    controls: &[[Q; 3]],
    center: &[Q; 2],
    radius: &Q,
) -> Result<Q, RoundedBoundaryError> {
    if controls.is_empty() || radius <= &Q::zero() {
        return Err(RoundedBoundaryError::InvalidCircle);
    }
    let weights: Vec<Q> = controls.iter().map(|control| control[2].clone()).collect();
    let minimum_weight = weights
        .iter()
        .min()
        .ok_or(RoundedBoundaryError::InvalidControlNet)?;
    if !minimum_weight.is_positive() {
        return Err(RoundedBoundaryError::InvalidControlNet);
    }
    let x = polynomial::bernstein_to_power(
        &controls
            .iter()
            .map(|control| &control[0] - &center[0] * &control[2])
            .collect::<Vec<_>>(),
    );
    let y = polynomial::bernstein_to_power(
        &controls
            .iter()
            .map(|control| &control[1] - &center[1] * &control[2])
            .collect::<Vec<_>>(),
    );
    let w = polynomial::bernstein_to_power(&weights);
    let squared_radius = radius * radius;
    let residual = polynomial::sub(
        &polynomial::add(&polynomial::mul(&x, &x), &polynomial::mul(&y, &y)),
        &polynomial::scale(&polynomial::mul(&w, &w), &squared_radius),
    );
    let degree = 2 * (controls.len() - 1);
    let bernstein = polynomial::power_to_bernstein(&residual, degree)
        .map_err(|_| RoundedBoundaryError::InvalidControlNet)?;
    let max_residual = bernstein
        .iter()
        .map(Signed::abs)
        .max()
        .ok_or(RoundedBoundaryError::InvalidControlNet)?;
    Ok(max_residual / (radius * minimum_weight * minimum_weight))
}

/// Bound the radial error on an exact proof subdivision. The initial bisection
/// prevents broad arcs from paying for one loose whole-span Bernstein hull;
/// further bisections are proof-only and never alter the candidate geometry.
fn circle_radial_bound_with_subdivision(
    controls: &[[Q; 3]],
    center: &[Q; 2],
    radius: &Q,
    tolerance: &Q,
) -> Result<Q, RoundedBoundaryError> {
    let half = q_half();
    let (left, right) = bezier::split(controls, &half);
    let mut pending = vec![(left, 1_usize), (right, 1_usize)];
    let mut visited = 0_usize;
    let mut global_bound = Q::zero();
    while let Some((span, depth)) = pending.pop() {
        visited += 1;
        if visited > MAX_CIRCLE_BOUND_PROOF_NODES {
            return Err(RoundedBoundaryError::ProofBudgetExceeded);
        }
        let bound = circle_radial_bound(&span, center, radius)?;
        if bound <= *tolerance {
            global_bound = global_bound.max(bound);
            continue;
        }
        if depth >= MAX_CIRCLE_BOUND_SUBDIVISION_DEPTH {
            return Err(RoundedBoundaryError::ProofBudgetExceeded);
        }
        let (left, right) = bezier::split(&span, &half);
        pending.push((left, depth + 1));
        pending.push((right, depth + 1));
    }
    Ok(global_bound)
}

fn q_half() -> Q {
    Q::new(BigInt::one(), BigInt::from(2))
}

/// Certify one positively oriented outer boundary and disjoint, negatively
/// oriented holes. Curves are refined only in a proof copy; source spans stay
/// unchanged. This reuses the repository's exact hull and endpoint-homotopy
/// certificates rather than adding a second intersection implementation.
pub(crate) fn certify_region_boundaries(
    outer: Loop,
    holes: Vec<Loop>,
) -> Result<RegionBoundaryCertificate, RoundedBoundaryError> {
    certify_closed_loop(&outer)?;
    for hole in &holes {
        certify_closed_loop(hole)?;
    }
    let zero = Q::zero();
    let one = Q::one();
    let sketch = Sketch {
        base_operation_id: outer.recipe_id.clone(),
        outer,
        operations: holes
            .into_iter()
            .map(|contour| Operation {
                operation_id: contour.recipe_id.clone(),
                add: false,
                z: [zero.clone(), one.clone()],
                contour,
            })
            .collect(),
        height: one,
    };
    let proof = curved_skeleton::certify_separation(sketch)
        .map_err(RoundedBoundaryError::BoundaryNotCertified)?;
    if curved_skeleton::loop_orientation(&proof.outer.spans) <= Q::zero()
        || proof.operations.iter().any(|operation| {
            curved_skeleton::loop_orientation(&operation.contour.spans) >= Q::zero()
        })
    {
        return Err(RoundedBoundaryError::BoundaryNotCertified(
            "rounded boundary orientation does not place material on the left",
        ));
    }
    let refined_span_counts = std::iter::once(proof.outer.spans.len())
        .chain(
            proof
                .operations
                .iter()
                .map(|operation| operation.contour.spans.len()),
        )
        .collect();
    Ok(RegionBoundaryCertificate {
        contour_count: 1 + proof.operations.len(),
        refined_span_counts,
    })
}

/// Require every positive-weight rational span to meet its successor at the
/// same exact projective point. This validates without changing or repairing
/// any controls.
fn certify_closed_loop(contour: &Loop) -> Result<(), RoundedBoundaryError> {
    if contour.spans.is_empty()
        || contour.spans.iter().any(|span| {
            span.controls.len() < 2 || span.controls.iter().any(|point| !point[2].is_positive())
        })
    {
        return Err(RoundedBoundaryError::BoundaryNotCertified(
            "rounded contour contains an empty or invalid span",
        ));
    }
    for index in 0..contour.spans.len() {
        let end = contour.spans[index]
            .controls
            .last()
            .ok_or(RoundedBoundaryError::InvalidControlNet)?;
        let next_start = contour.spans[(index + 1) % contour.spans.len()]
            .controls
            .first()
            .ok_or(RoundedBoundaryError::InvalidControlNet)?;
        if !bezier::projectively_equal(end, next_start) {
            return Err(RoundedBoundaryError::BoundaryNotCertified(
                "rounded contour spans do not form an exactly closed chain",
            ));
        }
    }
    Ok(())
}

/// Certify a cell net with the exact local Jacobian verifier from PR 421.
pub(crate) fn certify_cell_orientation(
    degrees: [usize; 2],
    controls: &[[i64; 3]],
) -> Result<StrictPositivityCertificate, RoundedBoundaryError> {
    certify_positive_orientation(degrees, controls, 4_096, 12).map_err(|error| match error {
        PlanarOrientationError::InvalidNet => RoundedBoundaryError::InvalidControlNet,
        PlanarOrientationError::NonPositive => RoundedBoundaryError::NonPositivePatch,
        PlanarOrientationError::BudgetExceeded => RoundedBoundaryError::ProofBudgetExceeded,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(numerator: i64, denominator: i64) -> Q {
        Q::new(numerator.into(), denominator.into())
    }

    fn line(start: [Q; 2], end: [Q; 2], id: &str) -> curved_skeleton::Span {
        curved_skeleton::Span {
            entity_id: id.to_owned(),
            source: None,
            controls: vec![
                [start[0].clone(), start[1].clone(), Q::one()],
                [end[0].clone(), end[1].clone(), Q::one()],
            ],
            exact_line: true,
            corner_profile: false,
        }
    }

    fn quadratic(
        start: [Q; 2],
        control: [Q; 2],
        end: [Q; 2],
        weight: Q,
        id: &str,
    ) -> curved_skeleton::Span {
        curved_skeleton::Span {
            entity_id: id.to_owned(),
            source: None,
            controls: vec![
                [start[0].clone(), start[1].clone(), Q::one()],
                [&control[0] * &weight, &control[1] * &weight, weight],
                [end[0].clone(), end[1].clone(), Q::one()],
            ],
            exact_line: false,
            corner_profile: false,
        }
    }

    fn polygon(vertices: &[[i64; 2]], id: &str) -> Loop {
        let spans = (0..vertices.len())
            .map(|index| {
                line(
                    vertices[index].map(|value| Q::from_integer(value.into())),
                    vertices[(index + 1) % vertices.len()]
                        .map(|value| Q::from_integer(value.into())),
                    &format!("{id}-{index}"),
                )
            })
            .collect();
        Loop {
            recipe_id: id.to_owned(),
            spans,
        }
    }

    fn rounded_outer(id: &str) -> Loop {
        let p = |x: i64, y: i64| [Q::from_integer(x.into()), Q::from_integer(y.into())];
        let mut spans = vec![line(p(-3, -4), p(3, -4), "bottom")];
        spans.push(quadratic(p(3, -4), p(4, -4), p(4, -3), q(3, 5), "br"));
        spans.push(line(p(4, -3), p(4, 3), "right"));
        spans.push(quadratic(p(4, 3), p(4, 4), p(3, 4), q(3, 5), "tr"));
        spans.push(line(p(3, 4), p(-3, 4), "top"));
        spans.push(quadratic(p(-3, 4), p(-4, 4), p(-4, 3), q(3, 5), "tl"));
        spans.push(line(p(-4, 3), p(-4, -3), "left"));
        spans.push(quadratic(p(-4, -3), p(-4, -4), p(-3, -4), q(3, 5), "bl"));
        Loop {
            recipe_id: id.to_owned(),
            spans,
        }
    }

    fn two_arc_lens() -> Loop {
        let p = |x: i64, y: i64| [Q::from_integer(x.into()), Q::from_integer(y.into())];
        Loop {
            recipe_id: "lens".to_owned(),
            spans: vec![
                quadratic(p(1, 0), p(0, 2), p(-1, 0), Q::one(), "upper"),
                quadratic(p(-1, 0), p(0, -2), p(1, 0), Q::one(), "lower"),
            ],
        }
    }

    fn transform(loop_: &mut Loop, scale: &Q, translation: [Q; 2], quarter_turns: usize) {
        for span in &mut loop_.spans {
            for control in &mut span.controls {
                let x = &control[0] / &control[2];
                let y = &control[1] / &control[2];
                let (x, y) = match quarter_turns % 4 {
                    0 => (x, y),
                    1 => (-y, x),
                    2 => (-x, -y),
                    _ => (y, -x),
                };
                control[0] = (&x * scale + &translation[0]) * &control[2];
                control[1] = (&y * scale + &translation[1]) * &control[2];
            }
        }
    }

    fn seeded_region(seed: u64) -> (Loop, Vec<Loop>) {
        let factor = Q::from_integer((seed % 13 + 1).into());
        let translation = [
            Q::from_integer((seed as i64 * 101).into()),
            Q::from_integer(BigInt::from(-(seed as i64 * 73))),
        ];
        let mut outer = rounded_outer("outer");
        transform(&mut outer, &factor, translation.clone(), seed as usize);
        let count = seed as usize % 3;
        let mut holes = Vec::new();
        for hole_index in 0..count {
            let center_x = if count == 1 {
                0
            } else if hole_index == 0 {
                -2
            } else {
                2
            };
            let vertices = [
                [center_x - 1, -1],
                [center_x - 1, 1],
                [center_x + 1, 1],
                [center_x + 1, -1],
            ];
            let mut hole = polygon(&vertices, &format!("hole-{hole_index}"));
            transform(&mut hole, &factor, translation.clone(), seed as usize);
            holes.push(hole);
        }
        (outer, holes)
    }

    #[test]
    fn fifty_generated_rational_regions_pass_pose_and_scale_variants() {
        for seed in 0..50_u64 {
            let (outer, holes) = seeded_region(seed);
            let source_outer = outer.clone();
            let local_size = Q::from_integer((seed % 13 + 1).into()) * Q::from_integer(10.into());
            let certificate = round_and_certify_region(&outer, &holes, &local_size)
                .unwrap_or_else(|error| panic!("seed {seed}: {error:?}"));
            assert!(certificate.boundary.contour_count >= 1);
            assert_eq!(
                certificate.boundary.refined_span_counts.len(),
                certificate.boundary.contour_count
            );
            assert!(
                certificate.grid.step * BigInt::from(ROUNDING_SAFETY_DIVISOR)
                    <= certificate.grid.allowed_deviation
            );
            assert_eq!(outer, source_outer);
        }
    }

    #[test]
    fn contour_near_misses_refuse_without_a_boundary_certificate() {
        let outer = polygon(&[[-4, -4], [4, -4], [4, 4], [-4, 4]], "outer");
        let crossing = polygon(&[[3, -1], [3, 1], [5, 1], [5, -1]], "crossing");
        assert!(certify_region_boundaries(outer.clone(), vec![crossing]).is_err());

        let outside = polygon(&[[5, -1], [5, 1], [6, 1], [6, -1]], "outside");
        assert!(certify_region_boundaries(outer.clone(), vec![outside]).is_err());

        let figure_eight = polygon(&[[-4, -2], [4, 2], [-4, 2], [4, -2]], "figure-eight");
        assert!(certify_region_boundaries(figure_eight, Vec::new()).is_err());

        let repeated = polygon(
            &[
                [-4, -4],
                [4, -4],
                [4, 4],
                [-4, 4],
                [-4, -4],
                [4, -4],
                [4, 4],
                [-4, 4],
            ],
            "repeated",
        );
        assert!(certify_region_boundaries(repeated, Vec::new()).is_err());
    }

    #[test]
    fn open_contours_and_one_grid_step_gaps_are_refused_without_repair() {
        let closed_outer = polygon(&[[-4, -4], [4, -4], [4, 4], [-4, 4]], "outer");

        let mut missing_final_side = closed_outer.clone();
        missing_final_side.spans.pop();
        let unchanged = missing_final_side.clone();
        assert!(certify_region_boundaries(missing_final_side.clone(), Vec::new()).is_err());
        assert_eq!(missing_final_side, unchanged);

        let mut missing_middle_side = closed_outer.clone();
        missing_middle_side.spans.remove(1);
        assert!(certify_region_boundaries(missing_middle_side, Vec::new()).is_err());

        let semicircle = Loop {
            recipe_id: "open-semicircle-hole".to_owned(),
            spans: vec![quadratic(
                [Q::one(), Q::zero()],
                [Q::zero(), Q::one()],
                [-Q::one(), Q::zero()],
                q(1, 2),
                "semicircle",
            )],
        };
        assert!(certify_region_boundaries(closed_outer.clone(), vec![semicircle]).is_err());

        let mut displaced_arc = rounded_outer("displaced-arc");
        let arc = &mut displaced_arc.spans[1];
        for control in &mut arc.controls {
            control[0] += Q::from_integer(5.into()) * &control[2];
        }
        assert!(certify_region_boundaries(displaced_arc, Vec::new()).is_err());

        let grid = relative_dyadic_grid(&Q::from_integer(10.into())).unwrap();
        let mut one_grid_step_gap = closed_outer;
        let end = one_grid_step_gap.spans[0].controls.last_mut().unwrap();
        end[0] += &grid.step * &end[2];
        assert!(certify_region_boundaries(one_grid_step_gap, Vec::new()).is_err());
    }

    #[test]
    fn tight_but_positive_boundary_clearance_is_accepted() {
        let outer = polygon(&[[-4, -4], [4, -4], [4, 4], [-4, 4]], "outer");
        let epsilon = q(1, 1_000_000_000);
        let inner_x = Q::from_integer(4.into()) - &epsilon;
        let vertices = [
            [inner_x.clone(), q(-1, 1)],
            [q(3, 1), q(-1, 1)],
            [q(3, 1), q(1, 1)],
            [inner_x, q(1, 1)],
        ];
        let spans = (0..vertices.len())
            .map(|index| {
                line(
                    vertices[index].clone(),
                    vertices[(index + 1) % vertices.len()].clone(),
                    "near",
                )
            })
            .collect();
        let hole = Loop {
            recipe_id: "near-hole".to_owned(),
            spans,
        };
        assert!(certify_region_boundaries(outer, vec![hole]).is_ok());
    }

    #[test]
    fn two_span_curved_loop_is_oriented_after_proof_refinement() {
        let certificate = certify_region_boundaries(two_arc_lens(), Vec::new()).unwrap();
        assert_eq!(certificate.contour_count, 1);
        assert_eq!(certificate.refined_span_counts, vec![4]);
    }

    fn rational_circle_arc(scale: &Q, center: &[Q; 2]) -> Vec<[Q; 3]> {
        // A 106-degree rational quadratic arc with cos(half-angle)=3/5.
        let controls = [
            [q(15, 1), q(20, 1), q(5, 1)],
            [q(25, 1), q(0, 1), q(3, 1)],
            [q(15, 1), q(-20, 1), q(5, 1)],
        ];
        controls
            .iter()
            .map(|control| {
                let x = &control[0] / &control[2];
                let y = &control[1] / &control[2];
                [
                    (center[0].clone() + x * scale) * &control[2],
                    (center[1].clone() + y * scale) * &control[2],
                    control[2].clone(),
                ]
            })
            .collect()
    }

    fn broad_rational_circle_arc() -> Vec<[Q; 3]> {
        // A 147.48-degree rational quadratic arc: cos(half-angle)=7/25.
        vec![
            [q(175, 1), q(600, 1), q(25, 1)],
            [q(625, 1), q(0, 1), q(7, 1)],
            [q(175, 1), q(-600, 1), q(25, 1)],
        ]
    }

    #[test]
    fn broad_circle_arc_uses_subdivided_exact_radial_bounds() {
        let center = [Q::zero(), Q::zero()];
        let radius = Q::from_integer(25.into());
        let local_size = Q::from_integer(50.into());
        let source = broad_rational_circle_arc();
        let (rounded, grid) = round_planar_controls(&source, &local_size).unwrap();
        let whole_span_bound = circle_radial_bound(&rounded, &center, &radius).unwrap();
        let subdivided_bound = circle_radial_bound_with_subdivision(
            &rounded,
            &center,
            &radius,
            &grid.allowed_deviation,
        )
        .unwrap();
        assert!(subdivided_bound <= grid.allowed_deviation);
        assert!(subdivided_bound <= whole_span_bound);
        let (_, certificate) = round_circular_arc(&source, &center, &radius, &local_size).unwrap();
        assert_eq!(certificate.circle_deviation_upper, subdivided_bound);
    }

    #[test]
    fn relative_dyadic_circle_certificate_scales_from_micro_to_megamillimeters() {
        for scale in [q(1, 1_000_000), Q::from_integer(1_000_000.into())] {
            let center = [
                Q::from_integer(27.into()) * &scale,
                Q::from_integer(BigInt::from(-19)) * &scale,
            ];
            let source = rational_circle_arc(&scale, &center);
            let local_size = Q::from_integer(10.into()) * &scale;
            let radius = Q::from_integer(5.into()) * &scale;
            assert_eq!(
                circle_radial_bound(&source, &center, &radius).unwrap(),
                Q::zero()
            );
            let (rounded, certificate) =
                round_circular_arc(&source, &center, &radius, &local_size).unwrap();
            assert_eq!(
                rounded
                    .iter()
                    .map(|control| control[2].clone())
                    .collect::<Vec<_>>(),
                source
                    .iter()
                    .map(|control| control[2].clone())
                    .collect::<Vec<_>>()
            );
            assert!(certificate.input_deviation_upper <= certificate.grid.allowed_deviation);
            assert!(certificate.circle_deviation_upper <= certificate.grid.allowed_deviation);
            assert!(certificate
                .endpoint_deviation_squared
                .iter()
                .all(|distance| distance
                    <= &(&certificate.grid.allowed_deviation
                        * &certificate.grid.allowed_deviation)));
        }
    }

    #[test]
    fn circular_bound_rejects_an_incorrect_ideal_radius_and_nonpositive_weights() {
        let center = [Q::zero(), Q::zero()];
        let source = rational_circle_arc(&Q::one(), &center);
        let local_size = Q::from_integer(10.into());
        assert_eq!(
            round_circular_arc(&source, &center, &q(5_001, 1_000), &local_size),
            Err(RoundedBoundaryError::DeviationExceeded)
        );
        let mut malformed = source;
        malformed[1][2] = Q::zero();
        assert_eq!(
            round_circular_arc(&malformed, &center, &Q::from_integer(5.into()), &local_size),
            Err(RoundedBoundaryError::InvalidControlNet)
        );
    }

    #[test]
    fn relative_grid_refuses_nonpositive_or_unrepresentable_scales() {
        assert_eq!(
            relative_dyadic_grid(&Q::zero()),
            Err(RoundedBoundaryError::InvalidLocalSize)
        );
        let huge = Q::from_integer(BigInt::one() << 5_000);
        assert_eq!(
            relative_dyadic_grid(&huge),
            Err(RoundedBoundaryError::GridExponentOutOfRange)
        );
    }

    #[test]
    fn dyadic_grid_and_rounding_are_invariant_under_quarter_turn_and_translation() {
        let source = rational_circle_arc(&Q::one(), &[Q::zero(), Q::zero()]);
        let local_size = Q::from_integer(10.into());
        for quarter_turns in 0..4 {
            let translated = source
                .iter()
                .map(|control| {
                    let x = &control[0] / &control[2];
                    let y = &control[1] / &control[2];
                    let (x, y) = match quarter_turns {
                        0 => (x, y),
                        1 => (-y, x),
                        2 => (-x, -y),
                        _ => (y, -x),
                    };
                    [
                        (&x + Q::from_integer(100.into())) * &control[2],
                        (&y - Q::from_integer(43.into())) * &control[2],
                        control[2].clone(),
                    ]
                })
                .collect::<Vec<_>>();
            let (rounded, grid) = round_planar_controls(&translated, &local_size).unwrap();
            assert!(grid.step * BigInt::from(ROUNDING_SAFETY_DIVISOR) <= grid.allowed_deviation);
            for (old, new) in translated.iter().zip(rounded) {
                let dx = &new[0] / &new[2] - &old[0] / &old[2];
                let dy = &new[1] / &new[2] - &old[1] / &old[2];
                assert!(&dx * &dx + &dy * &dy <= &grid.allowed_deviation * &grid.allowed_deviation);
            }
        }
    }

    #[test]
    fn simple_patch_orientation_remains_a_separate_required_certificate() {
        let controls = [[0, 0, 1], [0, 0, 1], [0, 1, 1], [1, 0, 1]];
        assert!(certify_cell_orientation([1, 1], &controls).is_err());
        let positive = [[0, 0, 1], [0, 1, 1], [1, 0, 1], [1, 1, 1]];
        assert!(certify_cell_orientation([1, 1], &positive).is_ok());
    }
}
