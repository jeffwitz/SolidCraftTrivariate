//! Shared geometric tolerances. Distances are exact rational millimeters.

use crate::edge_ops::RationalMeasure;
use std::cmp::Ordering;

/// Host input quantization: one nanometer.
pub const QUANTUM: RationalMeasure = RationalMeasure {
    numerator: 1,
    denominator: 1_000_000,
};

/// Relative tie band for ranking otherwise equally small certified partitions.
/// A score comparison is never a geometric or regularity certificate.
pub(crate) const PLANNER_SCORE_TIE: f64 = 1e-12;

/// Maximum spectral condition number of a closed shared unit span.
pub const SHARED_MAX_KAPPA: usize = 50;

/// Angular quality bands for straight sections; the hard cap is unchanged.
pub const SECTION_ANGLE_TARGET: usize = 10;
pub const SECTION_ANGLE_NORMAL: usize = 20;

/// Maximum ratio of speeds along a regular section side.
pub const SECTION_SPEED_RATIO: usize = 4;

/// Dimensionless upper bound for relative placement of column events.
pub const COLUMN_RELATIVE: RationalMeasure = RationalMeasure {
    numerator: 1,
    denominator: 1_000_000,
};

/// Maximum certified displacement of a rounded planar control curve relative
/// to the local section size.
pub(crate) const ROUNDED_PLANAR_RELATIVE: RationalMeasure = RationalMeasure {
    numerator: 1,
    denominator: 1_000_000,
};

/// Default certified approximation envelope: one micrometer.
pub const APPROX: RationalMeasure = RationalMeasure {
    numerator: 1,
    denominator: 1_000,
};

/// Binary64 millimeter view for certified legacy algorithms whose interval
/// arithmetic is expressed in floating point.
pub fn approx_mm() -> f64 {
    APPROX.numerator as f64 / APPROX.denominator as f64
}

/// Resolve the host verification envelope from its reported tessellation
/// tolerance, with the input quantization as a lower bound.
pub fn host_match(
    reported_tessellation_tolerance: RationalMeasure,
) -> Result<RationalMeasure, &'static str> {
    let host = reported_tessellation_tolerance;
    if host.numerator <= 0 || host.denominator <= 0 {
        return Err("host tessellation tolerance must be positive");
    }
    let order = crate::exact::compare_positive_rationals(
        host.numerator as u128,
        host.denominator as u128,
        QUANTUM.numerator as u128,
        QUANTUM.denominator as u128,
    )?;
    Ok(if order != Ordering::Less {
        host
    } else {
        QUANTUM
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_policy_values_are_exact() {
        assert_eq!(
            QUANTUM,
            RationalMeasure {
                numerator: 1,
                denominator: 1_000_000
            }
        );
        assert_eq!(
            APPROX,
            RationalMeasure {
                numerator: 1,
                denominator: 1_000
            }
        );
        assert_eq!(approx_mm(), 0.001);
    }

    #[test]
    fn host_match_uses_reported_tolerance_with_quantization_floor() {
        assert_eq!(
            host_match(RationalMeasure {
                numerator: 1,
                denominator: 10_000
            })
            .unwrap(),
            RationalMeasure {
                numerator: 1,
                denominator: 10_000
            }
        );
        assert_eq!(
            host_match(RationalMeasure {
                numerator: 1,
                denominator: 2_000_000
            })
            .unwrap(),
            QUANTUM
        );
        assert!(host_match(RationalMeasure {
            numerator: 0,
            denominator: 1
        })
        .is_err());
    }
}

/// Dimensionless equilibrium and free residual limit for elastic solves.
pub const EQUILIBRIUM_RELATIVE: f64 = 1e-8;

/// Reduced relative equilibrium residual for polynomial reference solves.
pub const POLYNOMIAL_RESIDUAL: f64 = 1e-12;
/// Reduced relative equilibrium residual for interactive certified C0 jobs.
pub const DESKTOP_RESIDUAL: f64 = 1e-11;

/// Absolute storage error for tiny dimensionless field coefficients only.
/// Reserve seven signed i128 bits for the Q2 tensor conversion.
pub const JET_PACKING_BITS: usize = 120;
