//! Closed-span certificate for polynomial H1 fields on regular maps and simple rails.
//!
//! On a proof leaf meeting a single rail, s+t (inward normalized distances)
//! has zero Bernstein coefficients precisely on that rail and positive
//! coefficients everywhere else. The same coefficient pattern for N gives
//! m(s+t) <= N <= M(s+t) by taking extrema of the finite nonzero ratios.
//! Rescaling leaf coordinates and dividing by the bounded positive W^4
//! preserves the comparison with strictly positive constants. Hence both
//! inward derivatives are positive on the rail, where the map has rank two.
//! Bounded parametric Q2 gradients and cofactors give stiffness density
//! O(1/(s+t)), integrable across the two transverse coordinates.
use super::Result;
use crate::exact::{
    tensor_jacobian::homogeneous_jacobian_coefficients, tensor_subdivision::split_axis_half,
};
use num_rational::BigRational;
use num_traits::{Signed, Zero};

pub(super) type Rail = [(usize, bool); 2];
const PROOF_SPLITS: usize = 6;

fn indices(degrees: [usize; 3], n: usize) -> [usize; 3] {
    [
        n / ((1 + degrees[1]) * (1 + degrees[2])),
        (n / (1 + degrees[2])) % (1 + degrees[1]),
        n % (1 + degrees[2]),
    ]
}

fn on_rail(at: [usize; 3], degrees: [usize; 3], rail: &Rail) -> bool {
    rail.iter()
        .all(|&(axis, upper)| at[axis] == if upper { degrees[axis] } else { 0 })
}

fn detect(degrees: [usize; 3], values: &[BigRational]) -> Vec<Rail> {
    let mut rails = Vec::new();
    for a in 0..3 {
        for b in a + 1..3 {
            for s in [false, true] {
                for t in [false, true] {
                    let rail = [(a, s), (b, t)];
                    if values
                        .iter()
                        .enumerate()
                        .all(|(i, v)| v.is_zero() || !on_rail(indices(degrees, i), degrees, &rail))
                    {
                        rails.push(rail);
                    }
                }
            }
        }
    }
    rails
}

fn prove(
    degrees: [usize; 3],
    coefficients: &[BigRational],
    rails: &[Rail],
    depth: usize,
) -> Result<()> {
    // When multiple parallel rails meet a single cell, first isolate their
    // neighborhoods. A crossing or collapsed face is outside this class.
    let isolated = rails.len() <= 1;
    if isolated
        && coefficients.iter().enumerate().all(|(i, v)| {
            if rails
                .first()
                .is_some_and(|r| on_rail(indices(degrees, i), degrees, r))
            {
                v.is_zero()
            } else {
                v.is_positive()
            }
        })
    {
        return Ok(());
    }
    if depth == PROOF_SPLITS {
        return Err("unproved simple-rail or regular native Jacobian");
    }
    let axis = depth % 3;
    let (left, right) = split_axis_half(degrees, coefficients, axis)?;
    for (upper, child) in [(false, left), (true, right)] {
        let local: Vec<_> = rails
            .iter()
            .copied()
            .filter(|r| !r.contains(&(axis, !upper)))
            .collect();
        prove(degrees, &child, &local, depth + 1)?;
    }
    Ok(())
}

pub(super) fn classify(degrees: [usize; 3], controls: &[[i64; 4]]) -> Result<Vec<Rail>> {
    if controls.iter().any(|h| h[3] <= 0) {
        return Err("nonpositive native geometry weight");
    }
    let (degrees, coefficients) = homogeneous_jacobian_coefficients(degrees, controls)?;
    let rails = detect(degrees, &coefficients);
    if let Some(first) = rails.first() {
        if rails
            .iter()
            .any(|r| r.map(|(axis, _)| axis) != first.map(|(axis, _)| axis))
        {
            return Err("intersecting or nonparallel singular rails");
        }
    }
    prove(degrees, &coefficients, &rails, 0)?;
    Ok(rails)
}
