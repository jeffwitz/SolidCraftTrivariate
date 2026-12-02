//! Certified material-volume changes for constant-profile extrusion edits.

use super::*;
use crate::exact::{bezier::Q, integration, polynomial as p};
use num_traits::{One, Zero};

pub(super) fn bounds(edit: &EditedFold) -> Result<(Q, Q)> {
    let (mut lo, mut hi) = if edit.right_angle {
        match edit.operation {
            EdgeOperation::Chamfer {
                setback_first_mm: a,
                setback_second_mm: b,
            } => {
                let area = measure(a)? * measure(b)? / Q::from_integer(2.into());
                (area.clone(), area)
            }
            EdgeOperation::Fillet { radius_mm } => {
                let r = measure(radius_mm)?;
                let (pl, ph) = integration::pi_interval();
                let four = Q::from_integer(4.into());
                (
                    &r * &r * (Q::one() - ph / &four),
                    &r * &r * (Q::one() - pl / four),
                )
            }
        }
    } else {
        let controls = &edit.metric_profile.controls;
        let components: [p::Polynomial; 3] = std::array::from_fn(|a| {
            p::bernstein_to_power(
                &controls
                    .iter()
                    .map(|h| Q::from_integer(h[a].into()))
                    .collect::<Vec<_>>(),
            )
        });
        let numerator = p::sub(
            &p::mul(&components[0], &p::derivative(&components[1])),
            &p::mul(&components[1], &p::derivative(&components[0])),
        );
        let denominator = p::mul(&components[2], &components[2]);
        let (a, b) = integration::rational_integral_bounds(&numerator, &denominator, 8)
            .map_err(|e| error(RefusalCode::CertificateIndeterminate, e))?;
        let two = Q::from_integer(2.into());
        if edit.material_added {
            (-b / &two, -a / two)
        } else {
            (a / &two, b / two)
        }
    };
    if lo < Q::zero() || hi < lo {
        return Err(error(
            RefusalCode::CertificateIndeterminate,
            "section area sign is not certified",
        ));
    }
    lo *= &edit.edge_height;
    hi *= &edit.edge_height;
    Ok(if edit.material_added {
        (lo, hi)
    } else {
        (-hi, -lo)
    })
}

fn measure(value: RationalMeasure) -> Result<Q> {
    if !value.is_positive() {
        return Err(error(
            RefusalCode::SizeExceedsLocalLimit,
            "nonpositive treatment size",
        ));
    }
    Ok(Q::new(value.numerator.into(), value.denominator.into()))
}

pub(super) fn delta(
    new: &[EditedFold],
    old: Option<&Vec<EditedFold>>,
) -> Result<(RationalMeasure, RationalMeasure)> {
    let mut lo = Q::zero();
    let mut hi = Q::zero();
    for edit in new {
        let (a, b) = bounds(edit)?;
        lo += a;
        hi += b;
    }
    if let Some(old) = old {
        for edit in old {
            let (a, b) = bounds(edit)?;
            lo -= b;
            hi -= a;
        }
    }
    let [center, bound] = integration::report_interval(&lo, &hi, 1_000_000_000_000)
        .map_err(|e| error(RefusalCode::ArithmeticOverflow, e))?;
    let measure = |r: crate::constraint_system::Ratio| RationalMeasure {
        numerator: r.numerator(),
        denominator: r.denominator(),
    };
    Ok((measure(center), measure(bound)))
}
