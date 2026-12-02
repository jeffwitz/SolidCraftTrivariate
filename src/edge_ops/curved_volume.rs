//! Certified material-volume interval for an assembled normal-coordinate band.

use super::{
    curved_band::normal_area_density, curved_collar_assembly::VolumeChart,
    local_edge_span::apply::refusal, request::RequestFailure, RationalMeasure, RefusalCode,
};
use crate::exact::{
    integration::{pi_interval, rational_integral_bounds},
    polynomial::{evaluate, scale},
};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational as Q;
use num_traits::{One, Signed, ToPrimitive, Zero};

type Interval = (Q, Q);

fn product(a: &Interval, b: &Interval) -> Interval {
    let values = [&a.0 * &b.0, &a.0 * &b.1, &a.1 * &b.0, &a.1 * &b.1];
    (
        values.iter().min().unwrap().clone(),
        values.iter().max().unwrap().clone(),
    )
}

/// In the chart c(s)+v(o(s)-c(s))+z*n, the Jacobian is q0(s)+v*q1(s).
/// Integrating the removed meridional region therefore needs only its area
/// and first radial moment. This uses the actual stored rational curves,
/// including certified approximate offsets, rather than a fitted circle.
pub(crate) fn removed_volume_interval(
    charts: &[VolumeChart],
    size: &Q,
    fillet: bool,
) -> Result<Interval, RequestFailure> {
    let (a, m) = if fillet {
        let (lo, hi) = pi_interval();
        let four = Q::from_integer(4.into());
        let moment = Q::new(5.into(), 6.into());
        (
            (
                size * (Q::one() - &hi / &four),
                size * (Q::one() - &lo / &four),
            ),
            (size * (&moment - hi / &four), size * (moment - lo / four)),
        )
    } else {
        let area = size / Q::from_integer(2.into());
        let moment = size / Q::from_integer(6.into());
        ((area.clone(), area), (moment.clone(), moment))
    };
    let mut total = (Q::zero(), Q::zero());
    for chart in charts {
        let density = normal_area_density(&chart.source, &chart.offset, &chart.unit_inward)
            .map_err(|e| {
                refusal(
                    RefusalCode::CertificateIndeterminate,
                    format!("curved volume chart: {e:?}"),
                )
            })?;
        let middle = evaluate(&density.constant_numerator, &Q::new(1.into(), 2.into()));
        if middle.is_zero() {
            return Err(refusal(
                RefusalCode::CertificateIndeterminate,
                "curved volume chart has no orientation",
            ));
        }
        let sign = if middle.is_positive() {
            Q::one()
        } else {
            -Q::one()
        };
        let integral = |p| {
            rational_integral_bounds(&scale(p, &sign), &density.denominator, 5)
                .map_err(|e| refusal(RefusalCode::CertificateIndeterminate, e))
        };
        let first = product(&a, &integral(&density.constant_numerator)?);
        let second = product(&m, &integral(&density.linear_numerator)?);
        total.0 += first.0 + second.0;
        total.1 += first.1 + second.1;
    }
    if charts.is_empty() || total.1 <= Q::zero() {
        return Err(refusal(
            RefusalCode::CertificateIndeterminate,
            "curved removed-volume enclosure is empty",
        ));
    }
    // The independently established subset/coverage proof also gives V>=0.
    total.0 = total.0.max(Q::zero());
    Ok(total)
}

/// Round a signed representative and its absolute enclosure error outwards,
/// with the same decimal reporting precision as the straight-edge operator.
pub(crate) fn report_interval(
    interval: Interval,
) -> Result<(RationalMeasure, RationalMeasure), RequestFailure> {
    let denominator = BigInt::from(1_000_000_000_000_i128);
    let centre = (&interval.0 + &interval.1) / Q::from_integer(2.into());
    let scaled = &centre * Q::from_integer(denominator.clone());
    let rounded = Q::new(
        scaled.numer().div_floor(scaled.denom()),
        denominator.clone(),
    );
    let error = (&rounded - &interval.0)
        .abs()
        .max((&interval.1 - &rounded).abs());
    let scaled_error = error * Q::from_integer(denominator.clone());
    let upper = Q::new(
        scaled_error.numer().div_ceil(scaled_error.denom()),
        denominator,
    );
    Ok((measure(&(-rounded))?, measure(&upper)?))
}

pub(crate) fn measure(value: &Q) -> Result<RationalMeasure, RequestFailure> {
    Ok(RationalMeasure {
        numerator: value.numer().to_i128().ok_or_else(|| {
            refusal(
                RefusalCode::ArithmeticOverflow,
                "curved report numerator exceeds i128",
            )
        })?,
        denominator: value.denom().to_i128().ok_or_else(|| {
            refusal(
                RefusalCode::ArithmeticOverflow,
                "curved report denominator exceeds i128",
            )
        })?,
    })
}
