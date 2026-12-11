//! Single shared rational events for two side planes meeting the left half of a circle.
use crate::exact::{
    bezier::Q,
    polynomial::{rational_sqrt, sqrt_enclosure},
};
use num_traits::{One, Signed, Zero};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CircleContact {
    /// Physical coordinates in the orthonormal section frame.
    pub point: [Q; 2],
    /// Half-angle parameter, positive toward +y from the leftmost point.
    pub t: Q,
    /// Certified Euclidean error from the ideal crossing, in millimeters.
    pub error_mm: Q,
}

fn point(center: &[Q; 2], radius: &Q, t: Q, error_mm: Q) -> CircleContact {
    let square = &t * &t;
    let scale = radius / (Q::one() + &square);
    let point = [
        &center[0] - &scale * (Q::one() - square),
        &center[1] + (&scale + &scale) * &t,
    ];
    CircleContact { point, t, error_mm }
}

fn contact(center: &[Q; 2], radius: &Q, y: &Q) -> Result<CircleContact, &'static str> {
    let q = (y - &center[1]) / radius;
    if q.abs() >= Q::one() {
        return Err("circle_contact_not_transverse");
    }
    let radicand = Q::one() - &q * &q;
    if let Some(root) = rational_sqrt(&radicand) {
        return Ok(point(center, radius, q / (Q::one() + root), Q::zero()));
    }
    let approx = crate::tolerance::APPROX;
    let tolerance = Q::new(approx.numerator.into(), approx.denominator.into());
    // Signed endpoint division encloses the ideal parameter for either sign of q.
    let mut bits = 1;
    loop {
        let (lo, hi) = sqrt_enclosure(&radicand, bits)?;
        let a = &q / (Q::one() + lo);
        let b = &q / (Q::one() + hi);
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        let budget = &tolerance / (radius + radius);
        if &hi - &lo <= &budget / Q::from_integer(8.into()) {
            // Reserve enough room to enclose the true parameter for either endpoint.
            // Keep the search inside the open semicircle even near a tangent.
            let half = Q::new(1.into(), 2.into());
            let min = (&hi - &budget).max((&lo - Q::one()) * &half);
            let max = (&lo + &budget).min((&hi + Q::one()) * half);
            if let Some(t) = crate::exact::simplest_rational_between(&min, &max) {
                // The circular parametrization has speed 2R/(1+t²), bounded by 2R.
                let error = (radius + radius) * (&t - lo).abs().max((&t - hi).abs());
                return Ok(point(center, radius, t, error));
            }
        }
        bits += 1;
    }
}

/// Find both contacts, ordered along +y. One returned point is shared by all
/// incident cylindrical and transverse traces; exact rational events have zero error.
pub fn left_circle_contacts(
    center: &[Q; 2],
    radius: &Q,
    ordinates: &[Q; 2],
) -> Result<[CircleContact; 2], &'static str> {
    if radius <= &Q::zero() || ordinates[0] >= ordinates[1] {
        return Err("circle_contact_invalid_input");
    }
    let lower = contact(center, radius, &ordinates[0])?;
    let upper = contact(center, radius, &ordinates[1])?;
    if lower.t >= upper.t {
        return Err("circle_contact_order_indeterminate");
    }
    Ok([lower, upper])
}
