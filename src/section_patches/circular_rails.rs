//! Shared wall-contact curves for a pair of height-synchronized cutter rails.
//! Local rail controls are (w*y,w*z,w); output is (w*x,w*y,w*z,w).
use crate::exact::{
    bezier::{elevate, Q},
    polynomial::{
        add, bernstein_to_power, degree, derivative, mul, polynomial_square_root,
        power_to_bernstein, scale, sub, Polynomial,
    },
};
use num_traits::Signed;

fn positive(p: &Polynomial) -> Result<bool, &'static str> {
    Ok(power_to_bernstein(p, degree(p))?.iter().all(Q::is_positive))
}

/// On the cylindrical wall, lift both rails to the branch x < center.x.
/// The exact seams preserve the cutter parameters, the circle, and both
/// rails' physical heights. Weights are normalized by a constant per rail.
/// Both inputs and results use the same local orthonormal frame.
/// This certifies the two curves, not a cut through the pocket.
pub fn circular_crossing_rails(
    center: &[Q; 2],
    radius: &Q,
    rails: [&[[Q; 3]]; 2],
) -> Result<[Vec<[Q; 4]>; 2], &'static str> {
    if !radius.is_positive() || rails.iter().any(|r| r.len() < 2) {
        return Err("crossing_invalid_rail");
    }
    let n = rails[0].len().max(rails[1].len()) - 1;
    // Reconcile independent constant projective gauges, without changing
    // either map. This first adapter requires common heights and weights.
    let gauge = |rail: &[[Q; 3]]| -> Result<Vec<[Q; 3]>, &'static str> {
        if rail.iter().any(|h| !h[2].is_positive()) {
            return Err("crossing_invalid_rail_weights");
        }
        Ok(rail
            .iter()
            .map(|h| std::array::from_fn(|i| &h[i] / &rail[0][2]))
            .collect())
    };
    // Check original weights before elevation can hide a nonpositive one.
    let [lower, upper] = [
        elevate(&gauge(rails[0])?, n)?,
        elevate(&gauge(rails[1])?, n)?,
    ];
    if lower.iter().zip(&upper).any(|(a, b)| a[1..] != b[1..]) {
        return Err("crossing_unsynchronized_rail");
    }
    let values = |rail: &[[Q; 3]], k: usize| {
        bernstein_to_power(&rail.iter().map(|h| h[k].clone()).collect::<Vec<_>>())
    };
    let z = values(&lower, 1);
    let w = values(&lower, 2);
    let z_derivative = sub(&mul(&derivative(&z), &w), &mul(&z, &derivative(&w)));
    if !positive(&z_derivative)? || !positive(&sub(&values(&upper, 0), &values(&lower, 0)))? {
        return Err("crossing_rail_order_uncertified");
    }
    let lift = |rail: &[[Q; 3]]| -> Result<Vec<[Q; 4]>, &'static str> {
        let y = values(rail, 0);
        let d = sub(&y, &scale(&w, &center[1]));
        let rw = scale(&w, radius);
        if !positive(&sub(&rw, &d))? || !positive(&add(&rw, &d))? {
            return Err("crossing_rail_outside_open_semicircle");
        }
        let square = sub(&mul(&rw, &rw), &mul(&d, &d));
        let root = polynomial_square_root(&square)
            .ok_or("crossing_rail_requires_new_parameter_or_approximation")?;
        if !positive(&root)? {
            return Err("crossing_rail_root_uncertified");
        }
        let x = power_to_bernstein(&sub(&scale(&w, &center[0]), &root), n)?;
        Ok(x.into_iter()
            .zip(rail)
            .map(|(x, p)| [x, p[0].clone(), p[1].clone(), p[2].clone()])
            .collect())
    };
    Ok([lift(&lower)?, lift(&upper)?])
}
