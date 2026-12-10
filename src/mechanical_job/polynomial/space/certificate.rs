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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        json::parse, mechanical_job::polynomial::space::build_certified, nurbs_body::NurbsBody,
    };

    #[test]
    fn native_sharp_and_filleted_pocket_span_certificates() {
        let cases = [
            (
                include_str!("../../../../tests/regressions/pocket_source_domain/compact.json"),
                9,
                123,
                4,
            ),
            (
                include_str!(
                    "../../../../docs/reviews/compact-pocket-fillet-rails/native-feature.json"
                ),
                13,
                171,
                8,
            ),
        ];
        for (history, cells, dofs, rails) in cases {
            let history = parse(history).unwrap();
            let body = NurbsBody::from_json(history.field("body").unwrap()).unwrap();
            let original = body.to_json();
            let space = build_certified(&body, cells).unwrap();
            assert!(build_certified(&body, cells - 1).is_err());
            assert_eq!(space.cells.len(), cells);
            assert_eq!(space.ndof, dofs);
            assert_eq!(
                space.cells.iter().map(|c| c.rails.len()).sum::<usize>(),
                rails
            );
            assert_eq!(body.to_json(), original);
        }
    }

    // X=(u,2uv+v^2,w) has det DX=2(u+v). The oracle tracks cyclic
    // permutations of the reference axes and independent chart reflections.
    #[test]
    fn generated_simple_rail_maps_in_all_chart_orientations() {
        let mut state = 0x5ca1e_u32;
        for seed in 0..50 {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            let scale = 1 + i64::from(state % 13);
            let shift = seed % 3;
            let upper = [seed % 2 != 0, seed % 4 >= 2, seed % 8 >= 4];
            let d = std::array::from_fn(|a| [1, 2, 1][(a + shift) % 3]);
            let mut net = Vec::new();
            for n in 0..12 {
                let idx = indices(d, n);
                let mut src = [0; 3];
                for a in 0..3 {
                    src[(a + shift) % 3] = if upper[a] { d[a] - idx[a] } else { idx[a] } as i64;
                }
                let [i, j, k] = src;
                let x = [i, i * j + i64::from(j == 2), k];
                let p: [i64; 3] = std::array::from_fn(|a| {
                    let sign = if upper[a] { -1 } else { 1 };
                    i64::from(state % 41) + a as i64 + sign * scale * x[(a + shift) % 3]
                });
                net.push([p[0], p[1], p[2], 1]);
            }
            let rail: Vec<_> = (0..3)
                .filter(|a| (a + shift) % 3 != 2)
                .map(|a| (a, upper[a]))
                .collect();
            assert_eq!(classify(d, &net).unwrap(), vec![[rail[0], rail[1]]]);
        }
    }

    #[test]
    fn refuses_accidental_zeros_and_higher_order_singularities() {
        let d = [2, 2, 1];
        // Scalar numerators with a double zero, an isolated vertex or a
        // negative subregion. All have finite values at interior Gauss nodes.
        for f in [0, 1, 2] {
            let net = (0..18)
                .map(|n| {
                    let [i, j, k] = indices(d, n);
                    let value = match f {
                        0 => 2 * i64::from(i == 2) + 2 * i64::from(j == 2) + i as i64 * j as i64,
                        1 => (i + j + k) as i64,
                        _ => (i + j) as i64 - 1,
                    };
                    BigRational::from_integer(value.into())
                })
                .collect::<Vec<_>>();
            assert!(prove(d, &net, &detect(d, &net), 0).is_err());
        }
    }
}
