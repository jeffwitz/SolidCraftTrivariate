//! Exact local orientation certificates for rational planar tensor patches.
use super::planar::nets;
use crate::exact::{polynomial::StrictPositivityCertificate, tensor_subdivision::IntegerNet};
use num_traits::Zero;

const MAX_PROOF_NODES: usize = 65_536;
const MAX_PROOF_DEPTH: usize = 32;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum PlanarOrientationError {
    InvalidNet,
    NonPositive,
    BudgetExceeded,
}

#[derive(Clone, Copy)]
struct Budget {
    nodes: usize,
    depth: usize,
}

#[derive(Default)]
struct Progress {
    visited: usize,
    leaves: usize,
    max_depth: usize,
}

/// Prove strict orientation of an integer homogeneous planar Bezier net.
///
/// The returned proof is local to this one patch. It says nothing about
/// boundary simplicity, containment, or intersections with other patches.
pub(crate) fn certify_positive_orientation(
    degrees: [usize; 2],
    controls: &[[i64; 4]],
    max_nodes: usize,
    max_depth: usize,
) -> Result<StrictPositivityCertificate, PlanarOrientationError> {
    if controls.iter().any(|control| control[2] != 0) {
        return Err(PlanarOrientationError::InvalidNet);
    }
    let [_, _, _, determinant, _] =
        nets(degrees, controls).map_err(|_| PlanarOrientationError::InvalidNet)?;
    if determinant.scale <= num_bigint::BigInt::zero() {
        return Err(PlanarOrientationError::InvalidNet);
    }
    if max_nodes == 0 || max_nodes > MAX_PROOF_NODES || max_depth > MAX_PROOF_DEPTH {
        return Err(PlanarOrientationError::BudgetExceeded);
    }
    let full_degrees = [
        degrees[0]
            .checked_mul(4)
            .ok_or(PlanarOrientationError::InvalidNet)?,
        degrees[1]
            .checked_mul(4)
            .ok_or(PlanarOrientationError::InvalidNet)?,
    ];
    let mut progress = Progress::default();
    certify_subpatch(
        &determinant,
        full_degrees,
        0,
        Budget {
            nodes: max_nodes,
            depth: max_depth,
        },
        &mut progress,
    )?;
    Ok(StrictPositivityCertificate {
        leaves: progress.leaves,
        max_depth: progress.max_depth,
    })
}

fn certify_subpatch(
    net: &IntegerNet,
    degrees: [usize; 2],
    depth: usize,
    budget: Budget,
    progress: &mut Progress,
) -> Result<(), PlanarOrientationError> {
    if progress.visited >= budget.nodes {
        return Err(PlanarOrientationError::BudgetExceeded);
    }
    progress.visited += 1;
    if has_nonpositive_corner(net, degrees) {
        return Err(PlanarOrientationError::NonPositive);
    }
    if net
        .coeff
        .iter()
        .all(|value| value > &num_bigint::BigInt::zero())
    {
        progress.leaves += 1;
        progress.max_depth = progress.max_depth.max(depth);
        return Ok(());
    }
    if depth >= budget.depth {
        return Err(PlanarOrientationError::BudgetExceeded);
    }
    let axis = depth % 2;
    let (left, right) = net
        .half(axis)
        .map_err(|_| PlanarOrientationError::InvalidNet)?;
    certify_subpatch(&left, degrees, depth + 1, budget, progress)?;
    certify_subpatch(&right, degrees, depth + 1, budget, progress)
}

fn has_nonpositive_corner(net: &IntegerNet, degrees: [usize; 2]) -> bool {
    let stride = degrees[1] + 1;
    let last_row = degrees[0] * stride;
    [0, degrees[1], last_row, last_row + degrees[1]]
        .into_iter()
        .any(|index| net.coeff[index] <= num_bigint::BigInt::zero())
}

#[cfg(test)]
mod tests {
    use super::*;

    const WEIGHT: i64 = 1_000;

    #[test]
    fn fifty_seeded_positive_nets_survive_pose_and_scale_changes() {
        for seed in 0..50_u64 {
            let controls = seeded_net(seed);
            let factor = i64::try_from(seed % 19 + 1).unwrap();
            for rotation in 0..4 {
                for swap_axes in [false, true] {
                    let placed = transform(
                        &controls,
                        factor,
                        seed as i64 * 101,
                        -(seed as i64) * 73,
                        rotation,
                        swap_axes,
                    );
                    let certificate = certify_positive_orientation([2, 2], &placed, 4_096, 12);
                    assert!(
                        certificate.is_ok(),
                        "seed {seed}, rotation {rotation}, swap {swap_axes}: {certificate:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn positive_nonuniform_homogeneous_weights_are_certified() {
        for seed in 0..50_u64 {
            let mut controls = seeded_net(seed);
            for u in 0..=2 {
                for v in 0..=2 {
                    let factor = i64::try_from((u + 1) * (v + 1)).unwrap();
                    for component in &mut controls[u * 3 + v] {
                        *component *= factor;
                    }
                }
            }
            let result = certify_positive_orientation([2, 2], &controls, 4_096, 12);
            assert!(result.is_ok(), "seed {seed}: {result:?}");
        }
    }

    #[test]
    fn exact_subdivision_rejects_an_interior_fold_with_positive_outer_corners() {
        let folded = folded_net(4);
        assert!(matches!(
            certify_positive_orientation([2, 2], &folded, 4_096, 12),
            Err(PlanarOrientationError::NonPositive)
        ));
    }

    #[test]
    fn exact_subdivision_rejects_a_zero_jacobian_boundary_point() {
        let singular = folded_net(2);
        assert!(matches!(
            certify_positive_orientation([2, 2], &singular, 4_096, 12),
            Err(PlanarOrientationError::NonPositive)
        ));
    }

    #[test]
    fn exhausted_proof_budget_is_not_a_certificate() {
        assert!(matches!(
            certify_positive_orientation([2, 2], &folded_net(4), 4_096, 0),
            Err(PlanarOrientationError::BudgetExceeded)
        ));
    }

    #[test]
    fn reversed_orientation_is_rejected() {
        let controls = (0..=2)
            .flat_map(|u| (0..=2).map(move |v| [2 - u, v, 0, 2]))
            .collect::<Vec<_>>();
        assert!(matches!(
            certify_positive_orientation([2, 2], &controls, 128, 8),
            Err(PlanarOrientationError::NonPositive)
        ));
    }

    #[test]
    fn invalid_weight_and_net_shape_are_refused() {
        let mut controls = seeded_net(1);
        controls[4][3] = 0;
        assert!(matches!(
            certify_positive_orientation([2, 2], &controls, 128, 8),
            Err(PlanarOrientationError::InvalidNet)
        ));
        assert!(matches!(
            certify_positive_orientation([2, 2], &controls[..8], 128, 8),
            Err(PlanarOrientationError::InvalidNet)
        ));
        controls[4][2] = 1;
        assert!(matches!(
            certify_positive_orientation([2, 2], &controls, 128, 8),
            Err(PlanarOrientationError::InvalidNet)
        ));
    }

    fn folded_net(center_lift: i64) -> Vec<[i64; 4]> {
        (0..=2)
            .flat_map(|u| {
                (0..=2).map(move |v| {
                    let center = i64::from(u == 1 && v == 1);
                    [u, v + center * center_lift, 0, 2]
                })
            })
            .collect()
    }

    fn seeded_net(seed: u64) -> Vec<[i64; 4]> {
        let mut state = seed + 1;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            ((state >> 32) % 21) as i64 - 10
        };
        let scale = i64::try_from(seed % 97 + 1).unwrap();
        let tx = next() * 10_000;
        let ty = next() * 10_000;
        let dx = next();
        let dy = next();
        (0..=2)
            .flat_map(|u| {
                (0..=2).map(move |v| {
                    let middle = i64::from(u == 1 && v == 1);
                    [
                        tx * WEIGHT + scale * i64::from(u) * WEIGHT / 2 + middle * scale * dx,
                        ty * WEIGHT + scale * i64::from(v) * WEIGHT / 2 + middle * scale * dy,
                        0,
                        WEIGHT,
                    ]
                })
            })
            .collect()
    }

    fn transform(
        controls: &[[i64; 4]],
        scale: i64,
        tx: i64,
        ty: i64,
        rotation: usize,
        swap_axes: bool,
    ) -> Vec<[i64; 4]> {
        (0..=2)
            .flat_map(|u| {
                (0..=2).map(move |v| {
                    let source = if swap_axes { v * 3 + u } else { u * 3 + v };
                    let [mut x, mut y, _, weight] = controls[source];
                    if swap_axes {
                        std::mem::swap(&mut x, &mut y);
                    }
                    let (x, y) = match rotation {
                        0 => (x, y),
                        1 => (-y, x),
                        2 => (-x, -y),
                        _ => (y, -x),
                    };
                    [scale * x + tx * weight, scale * y + ty * weight, 0, weight]
                })
            })
            .collect()
    }
}
