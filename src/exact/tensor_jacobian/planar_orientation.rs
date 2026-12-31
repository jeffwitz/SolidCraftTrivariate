//! Exact local orientation certificates for rational planar tensor patches.
use super::planar::nets;
use crate::exact::{polynomial::StrictPositivityCertificate, tensor_subdivision::IntegerNet};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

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
    controls: &[[i64; 3]],
    max_nodes: usize,
    max_depth: usize,
) -> Result<StrictPositivityCertificate, PlanarOrientationError> {
    let planar_controls = controls
        .iter()
        .map(|[x, y, weight]| [*x, *y, 0, *weight])
        .collect::<Vec<_>>();
    let [_, _, _, determinant, _] =
        nets(degrees, &planar_controls).map_err(|_| PlanarOrientationError::InvalidNet)?;
    certify_determinant(&determinant, degrees, max_nodes, max_depth)
}

/// Prove strict orientation for a rational homogeneous planar net. One exact
/// common denominator converts the net to arbitrary-precision integers before
/// using the same determinant and subdivision certificate as the integer path.
pub(crate) fn certify_positive_orientation_rational(
    degrees: [usize; 2],
    controls: &[[BigRational; 3]],
    max_nodes: usize,
    max_depth: usize,
) -> Result<StrictPositivityCertificate, PlanarOrientationError> {
    let width_u = degrees[0]
        .checked_add(1)
        .ok_or(PlanarOrientationError::InvalidNet)?;
    let width_v = degrees[1]
        .checked_add(1)
        .ok_or(PlanarOrientationError::InvalidNet)?;
    let expected = width_u
        .checked_mul(width_v)
        .ok_or(PlanarOrientationError::InvalidNet)?;
    if degrees.contains(&0)
        || controls.len() != expected
        || controls.iter().any(|control| !control[2].is_positive())
    {
        return Err(PlanarOrientationError::InvalidNet);
    }
    let common_denominator = controls
        .iter()
        .flatten()
        .fold(BigInt::one(), |lcm, value| lcm.lcm(value.denom()));
    let integer_controls: Vec<[BigInt; 4]> = controls
        .iter()
        .map(|control| {
            [
                clear_denominator(&control[0], &common_denominator),
                clear_denominator(&control[1], &common_denominator),
                BigInt::zero(),
                clear_denominator(&control[2], &common_denominator),
            ]
        })
        .collect();
    let [_, _, _, determinant, _] =
        nets(degrees, &integer_controls).map_err(|_| PlanarOrientationError::InvalidNet)?;
    certify_determinant(&determinant, degrees, max_nodes, max_depth)
}

fn clear_denominator(value: &BigRational, common_denominator: &BigInt) -> BigInt {
    value.numer() * (common_denominator / value.denom())
}

fn certify_determinant(
    determinant: &IntegerNet,
    degrees: [usize; 2],
    max_nodes: usize,
    max_depth: usize,
) -> Result<StrictPositivityCertificate, PlanarOrientationError> {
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
        determinant,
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
    const ARC_CASES: [(&str, [[i64; 3]; 9]); 6] = [
        (
            "flange_eight_holes",
            [
                [593_164_159, -509_278_079, 16_777_216],
                [686_354_271, -284_297_248, 16_777_216],
                [779_544_384, -59_316_416, 16_777_216],
                [580_114_039, -470_511_594, 15_500_126],
                [661_509_274, -274_006_114, 15_500_126],
                [742_904_511, -77_500_632, 15_500_126],
                [652_480_575, -533_847_743, 16_777_216],
                [745_670_687, -308_866_912, 16_777_216],
                [838_860_800, -83_886_080, 16_777_216],
            ],
        ),
        (
            "lever_tangent_top",
            [
                [-213_539_098, 1_723_488_538, 16_777_216],
                [-160_154_324, 1_670_103_763, 16_777_216],
                [-106_769_549, 1_616_718_989, 16_777_216],
                [-279_002_277, 1_510_577_910, 15_500_126],
                [-209_251_708, 1_481_686_278, 15_500_126],
                [-139_501_138, 1_452_794_646, 15_500_126],
                [-301_989_888, 1_509_949_440, 16_777_216],
                [-226_492_416, 1_509_949_440, 16_777_216],
                [-150_994_944, 1_509_949_440, 16_777_216],
            ],
        ),
        (
            "rod_tangent",
            [
                [3_415_841_178, -600_952_289, 16_777_216],
                [3_419_200_810, -545_733_694, 15_802_112],
                [3_782_521_395, -427_078_195, 16_777_216],
                [3_431_779_533, -759_536_921, 16_777_216],
                [3_487_489_577, -689_746_752, 15_802_112],
                [3_895_222_585, -539_779_386, 16_777_216],
                [3_447_717_888, -918_121_553, 16_777_216],
                [3_555_778_344, -833_759_810, 15_802_112],
                [4_007_923_776, -652_480_576, 16_777_216],
            ],
        ),
        (
            "rod_three_eyes",
            [
                [-1_258_291_200, 0, 16_777_216],
                [-1_128_267_776, 0, 16_777_216],
                [-998_244_352, 0, 16_777_216],
                [-1_234_113_487, -245_480_435, 16_454_846],
                [-1_088_406_878, -214_608_249, 16_616_031],
                [-942_700_270, -183_736_063, 16_777_216],
                [-1_162_509_486, -481_527_195, 16_777_216],
                [-1_024_832_837, -424_499_660, 16_777_216],
                [-887_156_188, -367_472_125, 16_777_216],
            ],
        ),
        (
            "rod_web_from_minus_10",
            [
                [4_007_923_776, -652_480_576, 16_777_216],
                [3_951_573_181, -596_129_981, 16_777_216],
                [3_895_222_586, -539_779_386, 16_777_216],
                [4_058_205_290, -512_650_699, 16_454_846],
                [4_011_372_480, -461_522_220, 16_616_031],
                [3_964_539_671, -410_393_741, 16_777_216],
                [4_207_950_156, -353_119_943, 16_777_216],
                [4_120_903_456, -317_064_020, 16_777_216],
                [4_033_856_756, -281_008_096, 16_777_216],
            ],
        ),
        (
            "tube_on_plate",
            [
                [-614_662_336, -134_217_728, 16_777_216],
                [-628_757_854, 22_084_991, 16_255_255],
                [-603_730_402, 177_013_524, 16_777_216],
                [-563_440_475, -123_032_918, 16_777_216],
                [-560_506_303, 17_699_345, 16_516_236],
                [-538_010_645, 157_744_516, 16_777_216],
                [-512_218_613, -111_848_107, 16_777_216],
                [-492_254_751, 13_313_700, 16_777_216],
                [-472_290_888, 138_475_508, 16_777_216],
            ],
        ),
    ];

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
    fn rational_arc_patches_from_six_public_histories_are_certified() {
        for (history, controls) in ARC_CASES {
            let result = certify_positive_orientation([2, 2], &controls, 4_096, 12);
            assert!(result.is_ok(), "{history}: {result:?}");
        }
    }

    #[test]
    fn rational_homogeneous_net_uses_the_same_exact_orientation_proof() {
        let half = BigRational::new(1.into(), 2.into());
        let positive = vec![
            [
                BigRational::from_integer(0.into()),
                BigRational::from_integer(0.into()),
                BigRational::from_integer(2.into()),
            ],
            [
                BigRational::from_integer(0.into()),
                BigRational::from_integer(2.into()),
                BigRational::from_integer(2.into()),
            ],
            [
                BigRational::from_integer(1.into()),
                BigRational::from_integer(0.into()),
                BigRational::from_integer(2.into()),
            ],
            [
                half.clone(),
                BigRational::from_integer(1.into()),
                BigRational::from_integer(1.into()),
            ],
        ];
        assert!(certify_positive_orientation_rational([1, 1], &positive, 4_096, 12).is_ok());

        let negative = vec![
            [
                BigRational::from_integer(0.into()),
                BigRational::from_integer(0.into()),
                BigRational::from_integer(1.into()),
            ],
            [
                BigRational::from_integer(0.into()),
                BigRational::from_integer(1.into()),
                BigRational::from_integer(1.into()),
            ],
            [
                BigRational::from_integer(BigInt::from(-1)),
                BigRational::from_integer(0.into()),
                BigRational::from_integer(1.into()),
            ],
            [
                BigRational::from_integer(BigInt::from(-1)),
                BigRational::from_integer(1.into()),
                BigRational::from_integer(1.into()),
            ],
        ];
        assert!(matches!(
            certify_positive_orientation_rational([1, 1], &negative, 4_096, 12),
            Err(PlanarOrientationError::NonPositive)
        ));
        assert!(certify_positive_orientation_rational([1, 1], &positive[..3], 4_096, 12).is_err());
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
            .flat_map(|u| (0..=2).map(move |v| [2 - u, v, 2]))
            .collect::<Vec<_>>();
        assert!(matches!(
            certify_positive_orientation([2, 2], &controls, 128, 8),
            Err(PlanarOrientationError::NonPositive)
        ));
    }

    #[test]
    fn invalid_weight_and_net_shape_are_refused() {
        let mut controls = seeded_net(1);
        controls[4][2] = 0;
        assert!(matches!(
            certify_positive_orientation([2, 2], &controls, 128, 8),
            Err(PlanarOrientationError::InvalidNet)
        ));
        assert!(matches!(
            certify_positive_orientation([2, 2], &controls[..8], 128, 8),
            Err(PlanarOrientationError::InvalidNet)
        ));
    }

    fn folded_net(center_lift: i64) -> Vec<[i64; 3]> {
        (0..=2)
            .flat_map(|u| {
                (0..=2).map(move |v| {
                    let center = i64::from(u == 1 && v == 1);
                    [u, v + center * center_lift, 2]
                })
            })
            .collect()
    }

    fn seeded_net(seed: u64) -> Vec<[i64; 3]> {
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
                        WEIGHT,
                    ]
                })
            })
            .collect()
    }

    fn transform(
        controls: &[[i64; 3]],
        scale: i64,
        tx: i64,
        ty: i64,
        rotation: usize,
        swap_axes: bool,
    ) -> Vec<[i64; 3]> {
        (0..=2)
            .flat_map(|u| {
                (0..=2).map(move |v| {
                    let source = if swap_axes { v * 3 + u } else { u * 3 + v };
                    let [mut x, mut y, weight] = controls[source];
                    if swap_axes {
                        std::mem::swap(&mut x, &mut y);
                    }
                    let (x, y) = match rotation {
                        0 => (x, y),
                        1 => (-y, x),
                        2 => (-x, -y),
                        _ => (y, -x),
                    };
                    [scale * x + tx * weight, scale * y + ty * weight, weight]
                })
            })
            .collect()
    }
}
