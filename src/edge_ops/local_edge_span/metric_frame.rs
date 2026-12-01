//! Certified rational frames for affine edge-treatment spans.
//!
//! An irrational Euclidean norm is represented by an exact square-root
//! interval. Contact parameters are rounded to the coarsest dyadic value that
//! meets the per-coordinate error budget; the resulting cut and both shared
//! traces remain rational and exact.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};

use crate::{
    bracket::BracketBlock,
    edge_ops::RationalMeasure,
    exact::{normalize_homogeneous, polynomial::sqrt_enclosure},
    tolerance::APPROX,
};

const ROOT_BITS: usize = 128;
pub(crate) const METRIC_DENOMINATOR: i128 = 1_000_000_000_000;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) enum MetricFrameError {
    DegenerateAxis,
    SizeExceedsAxis,
    ArithmeticOverflow,
    ApproximationUnavailable,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct ContactFrame {
    /// Rational cut parameter measured inward from the selected corner.
    pub parameter: BigRational,
    /// World displacement per millimeter in the local profile direction.
    pub scale_per_mm: BigRational,
    /// Upper bound on any one coordinate error of the contact point.
    pub coordinate_error_mm: BigRational,
    pub length_lower: BigRational,
    pub length_upper: BigRational,
    pub dyadic_bits: Option<usize>,
}

pub(crate) struct EndpointFrame {
    directions: [[i128; 3]; 2],
    scales_per_mm: [BigRational; 2],
}

/// Keep each longitudinal end plane while using the same physical transverse
/// setback. Check the approximation budget on the full sheared displacement,
/// not only on its projection perpendicular to the selected edge.
pub(crate) fn endpoint_frame(
    mut directions: [[i128; 3]; 2],
    projections: [[i128; 3]; 2],
    contact: &ContactFrame,
    scaled_distance: &BigRational,
    projection_scale: &BigRational,
    source_weight: i64,
    reverse: bool,
) -> Result<EndpointFrame, MetricFrameError> {
    let pivot = projections[1]
        .iter()
        .position(|value| *value != 0)
        .ok_or(MetricFrameError::DegenerateAxis)?;
    let ratio = BigRational::new(projections[0][pivot].into(), projections[1][pivot].into());
    if source_weight <= 0
        || ratio <= BigRational::zero()
        || &contact.parameter * &ratio >= BigRational::one()
    {
        return Err(MetricFrameError::SizeExceedsAxis);
    }
    let error = (&contact.parameter - scaled_distance / &contact.length_lower)
        .abs()
        .max((&contact.parameter - scaled_distance / &contact.length_upper).abs());
    let tolerance = BigRational::new(
        APPROX.numerator.into(),
        BigInt::from(APPROX.denominator) * BigInt::from(4),
    );
    for (direction, factor) in directions.iter().zip([BigRational::one(), ratio.clone()]) {
        for coordinate in direction {
            let bound = &error
                * &factor
                * BigRational::new(BigInt::from(*coordinate).abs(), source_weight.into());
            if bound > tolerance {
                return Err(MetricFrameError::ApproximationUnavailable);
            }
        }
    }
    let scale = &contact.scale_per_mm * projection_scale;
    let mut scales_per_mm = [scale.clone(), scale * ratio];
    if reverse {
        directions.reverse();
        scales_per_mm.reverse();
    }
    Ok(EndpointFrame {
        directions,
        scales_per_mm,
    })
}

pub(crate) fn contact_frame(
    vector: [i128; 3],
    distance_mm: &BigRational,
) -> Result<ContactFrame, MetricFrameError> {
    if distance_mm <= &BigRational::zero() {
        return Err(MetricFrameError::SizeExceedsAxis);
    }
    let squared = squared_length(vector)?;
    let (length_lower, length_upper) =
        sqrt_enclosure(&squared, ROOT_BITS).map_err(|_| MetricFrameError::ArithmeticOverflow)?;
    if length_lower.is_zero() {
        return Err(MetricFrameError::DegenerateAxis);
    }
    if distance_mm * distance_mm >= squared {
        return Err(MetricFrameError::SizeExceedsAxis);
    }

    if length_lower == length_upper {
        let parameter = distance_mm / &length_lower;
        return Ok(ContactFrame {
            parameter,
            scale_per_mm: BigRational::one() / &length_lower,
            coordinate_error_mm: BigRational::zero(),
            length_lower,
            length_upper,
            dyadic_bits: None,
        });
    }

    let alpha_lower = distance_mm / &length_upper;
    let alpha_upper = distance_mm / &length_lower;
    let midpoint = (&alpha_lower + &alpha_upper) / BigRational::from_integer(BigInt::from(2));
    let tolerance = BigRational::new(
        BigInt::from(APPROX.numerator),
        BigInt::from(APPROX.denominator) * BigInt::from(4),
    );

    for bits in 0..=96 {
        let parameter = nearest_dyadic(&midpoint, bits)?;
        if parameter <= BigRational::zero() || parameter >= BigRational::one() {
            continue;
        }
        let parameter_error = max_rational(
            (&parameter - &alpha_lower).abs(),
            (&parameter - &alpha_upper).abs(),
        );
        let coordinate_error = vector
            .iter()
            .map(|coordinate| {
                parameter_error.clone() * BigRational::from_integer(BigInt::from(*coordinate).abs())
            })
            .max()
            .unwrap_or_else(BigRational::zero);
        if coordinate_error <= tolerance {
            return Ok(ContactFrame {
                scale_per_mm: &parameter / distance_mm,
                parameter,
                coordinate_error_mm: coordinate_error,
                length_lower,
                length_upper,
                dyadic_bits: Some(bits),
            });
        }
    }
    Err(MetricFrameError::ApproximationUnavailable)
}

pub(crate) fn length_interval(
    vector: [i128; 3],
) -> Result<(BigRational, BigRational), MetricFrameError> {
    let squared = squared_length(vector)?;
    sqrt_enclosure(&squared, ROOT_BITS).map_err(|_| MetricFrameError::ArithmeticOverflow)
}

pub(crate) fn transform_tile_rational(
    mut tile: BracketBlock,
    origin: [i128; 3],
    wall: &EndpointFrame,
    cap: &EndpointFrame,
    edge_direction: [i128; 3],
    source_weight: i64,
) -> Result<BracketBlock, MetricFrameError> {
    if source_weight <= 0 || tile.degrees[2] != 1 {
        return Err(MetricFrameError::ArithmeticOverflow);
    }
    let mut rational_controls = Vec::with_capacity(tile.controls.len());
    let mut common_denominator = BigInt::one();
    let source_weight = BigInt::from(source_weight);
    for (index, control) in tile.controls.iter().enumerate() {
        // A longitudinal generator joins the two original end planes. Their
        // shear components must survive; projecting both ends perpendicular
        // to the edge changes the material partition at a terminal fan.
        let endpoint = index % 2;
        let [x, y, z, weight] = control.map(i128::from);
        if weight <= 0 {
            return Err(MetricFrameError::ArithmeticOverflow);
        }
        let weight = BigInt::from(weight);
        let mut world: [BigRational; 4] = std::array::from_fn(|_| BigRational::zero());
        for axis in 0..3 {
            world[axis] =
                BigRational::new(BigInt::from(origin[axis]) * &weight, source_weight.clone())
                    + &wall.scales_per_mm[endpoint]
                        * BigRational::from_integer(
                            BigInt::from(wall.directions[endpoint][axis]) * BigInt::from(x),
                        )
                    + &cap.scales_per_mm[endpoint]
                        * BigRational::from_integer(
                            BigInt::from(cap.directions[endpoint][axis]) * BigInt::from(y),
                        )
                    + BigRational::new(
                        BigInt::from(edge_direction[axis]) * BigInt::from(z),
                        source_weight.clone(),
                    );
            common_denominator = common_denominator.lcm(world[axis].denom());
        }
        world[3] = BigRational::from_integer(weight);
        common_denominator = common_denominator.lcm(world[3].denom());
        rational_controls.push(world);
    }

    let controls = rational_controls
        .iter()
        .map(|control| {
            let mut homogeneous = [0_i128; 4];
            for axis in 0..4 {
                let factor = &common_denominator / control[axis].denom();
                homogeneous[axis] = (control[axis].numer() * factor)
                    .to_i128()
                    .ok_or(MetricFrameError::ArithmeticOverflow)?;
            }
            Ok(homogeneous)
        })
        .collect::<Result<Vec<_>, MetricFrameError>>()?;
    let normalized =
        normalize_homogeneous(&controls).map_err(|_| MetricFrameError::ArithmeticOverflow)?;
    tile.controls = normalized
        .into_iter()
        .map(|control| {
            control
                .map(|value| i64::try_from(value).map_err(|_| MetricFrameError::ArithmeticOverflow))
                .into_iter()
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| MetricFrameError::ArithmeticOverflow)
        })
        .collect::<Result<Vec<[i64; 4]>, MetricFrameError>>()?;
    Ok(tile)
}

pub(crate) fn rational_measure_nearest(
    value: &BigRational,
) -> Result<RationalMeasure, MetricFrameError> {
    rational_measure_round(value, false)
}

pub(crate) fn rational_measure_ceil(
    value: &BigRational,
) -> Result<RationalMeasure, MetricFrameError> {
    rational_measure_round(value, true)
}

fn rational_measure_round(
    value: &BigRational,
    upward: bool,
) -> Result<RationalMeasure, MetricFrameError> {
    if value.is_negative() {
        return Err(MetricFrameError::ArithmeticOverflow);
    }
    let denominator = BigInt::from(METRIC_DENOMINATOR);
    let scaled = value.numer() * &denominator;
    let (quotient, remainder) = scaled.div_rem(value.denom());
    let rounded = if upward {
        if remainder.is_zero() {
            quotient
        } else {
            quotient + 1
        }
    } else if &remainder * BigInt::from(2) >= *value.denom() {
        quotient + 1
    } else {
        quotient
    };
    Ok(RationalMeasure {
        numerator: rounded
            .to_i128()
            .ok_or(MetricFrameError::ArithmeticOverflow)?,
        denominator: METRIC_DENOMINATOR,
    })
}

pub(crate) fn outward_scale_bounds(
    lower: &BigRational,
    upper: &BigRational,
) -> Result<(RationalMeasure, RationalMeasure), MetricFrameError> {
    if lower.is_negative() || upper < lower {
        return Err(MetricFrameError::ArithmeticOverflow);
    }
    Ok((
        rational_measure_floor(lower)?,
        rational_measure_round(upper, true)?,
    ))
}

fn rational_measure_floor(value: &BigRational) -> Result<RationalMeasure, MetricFrameError> {
    if value.is_negative() {
        return Err(MetricFrameError::ArithmeticOverflow);
    }
    let scaled = value.numer() * BigInt::from(METRIC_DENOMINATOR);
    let (quotient, _) = scaled.div_rem(value.denom());
    Ok(RationalMeasure {
        numerator: quotient
            .to_i128()
            .ok_or(MetricFrameError::ArithmeticOverflow)?,
        denominator: METRIC_DENOMINATOR,
    })
}

fn nearest_dyadic(value: &BigRational, bits: usize) -> Result<BigRational, MetricFrameError> {
    let scale = BigInt::one() << bits;
    let scaled_numerator = value.numer() * &scale;
    let (quotient, remainder) = scaled_numerator.div_rem(value.denom());
    let rounded = if &remainder * BigInt::from(2) >= *value.denom() {
        quotient + 1
    } else {
        quotient
    };
    Ok(BigRational::new(rounded, scale))
}

fn squared_length(vector: [i128; 3]) -> Result<BigRational, MetricFrameError> {
    let squared = vector.iter().fold(BigInt::zero(), |sum, coordinate| {
        let coordinate = BigInt::from(*coordinate);
        sum + &coordinate * &coordinate
    });
    if squared.is_zero() {
        return Err(MetricFrameError::DegenerateAxis);
    }
    Ok(BigRational::from_integer(squared))
}

fn max_rational(first: BigRational, second: BigRational) -> BigRational {
    first.max(second)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pythagorean_frame_remains_exact() {
        let frame = contact_frame(
            [3, 4, 0],
            &BigRational::new(BigInt::one(), BigInt::from(10)),
        )
        .unwrap();
        assert_eq!(
            frame.parameter,
            BigRational::new(BigInt::one(), BigInt::from(50))
        );
        assert_eq!(
            frame.scale_per_mm,
            BigRational::new(BigInt::one(), BigInt::from(5))
        );
        assert_eq!(frame.coordinate_error_mm, BigRational::zero());
        assert_eq!(frame.dyadic_bits, None);
    }

    #[test]
    fn irrational_frame_uses_minimal_dyadic_parameter_with_coordinate_bound() {
        let frame = contact_frame([1, 1, 0], &BigRational::one()).unwrap();
        assert!(frame.dyadic_bits.is_some());
        let tolerance = BigRational::new(
            BigInt::from(APPROX.numerator),
            BigInt::from(APPROX.denominator) * BigInt::from(4),
        );
        assert!(frame.coordinate_error_mm <= tolerance);
        let bits = frame.dyadic_bits.unwrap();
        assert!(bits > 0);
        let (_, root_upper) =
            sqrt_enclosure(&BigRational::from_integer(BigInt::from(2)), ROOT_BITS).unwrap();
        let (root_lower, _) =
            sqrt_enclosure(&BigRational::from_integer(BigInt::from(2)), ROOT_BITS).unwrap();
        let alpha_lower = BigRational::one() / root_upper;
        let alpha_upper = BigRational::one() / root_lower;
        let midpoint = (&alpha_lower + &alpha_upper) / BigRational::from_integer(BigInt::from(2));
        let previous = nearest_dyadic(&midpoint, bits - 1).unwrap();
        let previous_error = max_rational(
            (&previous - &alpha_lower).abs(),
            (&previous - &alpha_upper).abs(),
        );
        assert!(previous_error > tolerance || bits == 1);
    }

    #[test]
    fn contact_at_or_beyond_the_axis_limit_is_refused() {
        assert_eq!(
            contact_frame([1, 1, 0], &BigRational::from_integer(BigInt::from(2))),
            Err(MetricFrameError::SizeExceedsAxis)
        );
    }
}
