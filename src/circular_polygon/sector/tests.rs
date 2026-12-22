//! Verify the homogeneous polynomials, not just their projected loci.
use super::{Rail, Sweep};

// Closed form on a quarter at t/8; 64 clears the denominator of every
// quadratic and the native half-arc gauge is 8. The two sides of an
// internal radius must agree including their homogeneous weights.
fn analytic(rail: Rail, t: i128, quadrant: usize) -> [i128; 3] {
    let t = if quadrant % 2 == 0 { t } else { 8 - t };
    let [x, y, w] = match rail {
        Rail::Circle(r) => [
            i128::from(r) * (64 - t * t),
            i128::from(r) * 16 * t,
            64 + t * t,
        ],
        Rail::Guard(r) => [i128::from(r) * 8 * (8 - t), i128::from(r) * 8 * t, 64],
        Rail::Core(r) => [i128::from(r) * 8 * (8 - t), i128::from(r) * 8 * t, 128],
    };
    [
        if (1..=2).contains(&quadrant) { -x } else { x },
        if quadrant >= 2 { -y } else { y },
        w,
    ]
}

fn verify(sweep: &Sweep, center: [i32; 2], rails: [Rail; 2]) {
    let (h, shift, levels, den) = match *sweep {
        Sweep::Whole { height, shift } => (height, shift, [0, height], 1),
        Sweep::Slab { height, shift, z } => (height, shift, z, height),
    };
    let [h, d] = [h, den].map(i128::from);
    for q in 0..4 {
        for half in 0..2 {
            let net = sweep.sector(center, rails, q, half);
            assert_eq!(net.len(), 12);
            for (v, rail) in rails.into_iter().enumerate() {
                for (i, z) in levels.map(i128::from).into_iter().enumerate() {
                    let j = 2 * v + i;
                    // Five distinct values determine the angular polynomials;
                    // both endpoints suffice for the other linear variables.
                    for k in 0..=4_i128 {
                        let got: [i128; 4] = std::array::from_fn(|a| {
                            (4 - k).pow(2) * net[j][a]
                                + 2 * k * (4 - k) * net[j + 4][a]
                                + k * k * net[j + 8][a]
                        });
                        let [x, y, w] = analytic(rail, 4 * half as i128 + k, q);
                        assert_eq!(got[3], 2 * d * w);
                        assert_eq!(got[2], z * got[3]);
                        for (a, value) in [x, y].into_iter().enumerate() {
                            let relative = h * (got[a] - i128::from(center[a]) * got[3])
                                - z * i128::from(shift[a]) * got[3];
                            assert_eq!(relative, 2 * d * h * value);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn generated_sectors_match_the_polar_and_linear_polynomials() {
    let mut seed = 0x40b01ea4u64;
    for h in 10..60 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let r0 = 2 + ((seed >> 32) % 10) as i32;
        let x = (seed >> 48) as i32 % 9 - 4;
        for (center, shift, s) in [([x, 3], [-1, x], 1), ([1, 2 * x - 5], [-2 * x, -2], 2)] {
            let height = s * h;
            let r = r0 * s;
            let circle = Rail::Circle(r);
            for rails in [
                [Rail::Guard(2 * r), circle],
                [circle, Rail::Core(r)],
                [circle, Rail::Circle(r - s)],
            ] {
                verify(&Sweep::Whole { height, shift }, center, rails);
                verify(
                    &Sweep::Slab {
                        height,
                        shift,
                        z: [2 * s, height - s],
                    },
                    center,
                    rails,
                );
            }
        }
    }
}

#[test]
fn layers_reject_missing_endpoints_or_external_and_reversed_intervals() {
    use crate::exact::linear_layer;
    let net = [[1, 4, 0, 1], [9, 4, 8, 1]];
    assert_eq!(
        linear_layer(&net, 8, [1, 5]).unwrap(),
        [[16, 32, 8, 8], [48, 32, 40, 8]]
    );
    assert!(linear_layer(&net[..1], 8, [1, 5]).is_err());
    for z in [[-1, 2], [5, 4], [8, 8], [0, 9]] {
        assert!(linear_layer(&net, 8, z).is_err());
    }
}

#[test]
fn restricting_a_whole_prism_and_building_a_layer_commute() {
    // Include a very large input to exercise the widened products. Neither
    // conversion here assumes that the normalized slab would fit on disk.
    let r = i32::MAX / 2;
    for (center, shift, height, z) in [
        ([-5, 6], [3, -11], 27, [3, 18]),
        (
            [i32::MIN, i32::MAX],
            [i32::MIN, i32::MAX],
            i32::MAX,
            [1, i32::MAX - 1],
        ),
    ] {
        let whole = Sweep::Whole { height, shift };
        let slab = Sweep::Slab { height, shift, z };
        let restrict = |net: Vec<[i128; 4]>| {
            let stored: Vec<_> = net
                .iter()
                .map(|p| p.map(|v| i64::try_from(v).unwrap()))
                .collect();
            crate::exact::linear_layer(&stored, height, z).unwrap()
        };
        let rails = [Rail::Guard(2 * r), Rail::Circle(r)];
        for q in 0..4 {
            for half in 0..2 {
                assert_eq!(
                    restrict(whole.sector(center, rails, q, half)),
                    slab.sector(center, rails, q, half)
                );
            }
            assert_eq!(restrict(whole.core(center, r, q)), slab.core(center, r, q));
        }
    }
}
