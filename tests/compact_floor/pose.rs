use super::*;
use num_bigint::BigInt;
use solidcraft_trivariate::section_patches::floor_round::round_floor_eased_bounded;

// Compose two rational plane rotations, independently of the local basis
// used by the operator. All three global components of the height change.
const M: [[i128; 3]; 3] = [[25, 48, 36], [0, 39, -52], [-60, 20, 15]];
const DEN: i128 = 65;
fn transform(b: &WideNurbsBody, scale: i128, delta: [i128; 3]) -> WideNurbsBody {
    let mut turned = b.clone();
    for p in &mut turned.parents {
        for h in &mut p.controls {
            let before = *h;
            for k in 0..3 {
                h[k] = delta[k] * DEN * before[3]
                    + scale * (0..3).map(|j| M[k][j] * before[j]).sum::<i128>();
            }
            h[3] *= DEN;
        }
    }
    turned
}
fn trial(b: &WideNurbsBody, scale: i128, t: [i128; 3], slope: i128) {
    let law = FloorRadius {
        origin: [rat(35, 1), rat(25, 1), rat(4, 1)],
        radius: rat(1, 1),
        gradient: [rat(slope, 40), rat(0, 1), rat(0, 1)],
    };
    let rotated = FloorRadius {
        origin: std::array::from_fn(|i| {
            rat(
                t[i] * DEN
                    + scale
                        * (0..3)
                            .map(|j| M[i][j] * law.origin[j].numerator())
                            .sum::<i128>(),
                DEN,
            )
        }),
        radius: rat(scale, 1),
        gradient: std::array::from_fn(|i| rat(slope * M[i][0], DEN * 40)),
    };
    let run = |b: &WideNurbsBody, r: FloorRadius| {
        if slope == 0 {
            round_floor(b, FLOOR, "finish", r.radius).unwrap()
        } else {
            round_floor_eased_bounded(b, FLOOR, "finish", r).unwrap()
        }
    };
    let expected = transform(&run(b, law), scale, t);
    let input = transform(b, scale, t);
    let before = input.to_json();
    let actual = run(&input, rotated);
    assert_eq!(input.to_json(), before);
    assert_eq!(expected.interfaces, actual.interfaces);
    assert_eq!(expected.parents.len(), actual.parents.len());
    for (p, r) in expected.parents.iter().zip(&actual.parents) {
        assert_eq!(
            (&p.id, &p.knots, p.shape, p.degrees),
            (&r.id, &r.knots, r.shape, r.degrees)
        );
        for (u, v) in p.controls.iter().zip(&r.controls) {
            // A single projective multiplier per lattice.
            for j in 0..4 {
                assert_eq!(
                    BigInt::from(u[j]) * r.controls[0][3],
                    BigInt::from(v[j]) * p.controls[0][3]
                );
            }
        }
    }
}
#[test]
fn public_oblique_frames() {
    let b = source(None);
    trial(&b, 2, [7, -15, 2], 0);
    trial(&rational::swept(&b, 10, true), 2, [7, -15, 2], 1);
    let mut shear = b.clone();
    for p in &mut shear.parents {
        for h in &mut p.controls {
            h[0] += h[2]
        }
    }
    let before = shear.to_json();
    assert!(round_floor(&shear, FLOOR, "bad", rat(1, 1)).is_err());
    assert_eq!(shear.to_json(), before);
}
#[test]
fn generated_oblique_frames() {
    let mut seed = 20261228u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i128
    };
    let b = source(None);
    for _ in 0..50 {
        trial(
            &b,
            1 + next() % 5,
            std::array::from_fn(|_| next() % 61 - 30),
            next() % 3 - 1,
        )
    }
}
