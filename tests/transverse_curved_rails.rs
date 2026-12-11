use num_traits::One;
use solidcraft_trivariate::{
    exact::bezier::{evaluate, Q},
    section_patches::circular_crossing_rails,
};

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

// Polarize y = cy ± 2 R t/(1+t²), z = z0+(z1-z0) u, t affine
// in u. Trilinear blossom of W(t) * z(u) gives a genuine rational cubic.
fn rail(cy: &Q, r: &Q, t0: &Q, t1: &Q, z0: &Q, z1: &Q, sign: i64) -> Vec<[Q; 3]> {
    (0..4)
        .map(|i| {
            let t: Vec<_> = (0..3).map(|k| if k < i { t1 } else { t0 }).collect();
            let z: Vec<_> = (0..3).map(|k| if k < i { z1 } else { z0 }).collect();
            let ws: Vec<_> = (0..3)
                .map(|k| Q::one() + t[(k + 1) % 3] * t[(k + 2) % 3])
                .collect();
            let w = ws.iter().cloned().sum::<Q>() / q(3, 1);
            let y = cy * &w + q(sign * 2, 3) * r * t.into_iter().cloned().sum::<Q>();
            let zw = (0..3).map(|k| z[k] * &ws[k]).sum::<Q>() / q(3, 1);
            [y, zw, w]
        })
        .collect()
}

#[test]
fn moving_seams_retain_both_parametrizations_at_the_real_floor_and_its_neighbors() {
    let mut random = 0x71936d9_u64;
    for i in 0..50 {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        let shift = if i == 0 {
            0
        } else {
            (random >> 44) as i64 % 23 - 11
        };
        let scale = if i == 0 { q(1, 1) } else { q(2 + (i % 7), 3) };
        let c = [q(4 + shift, 1), q(4 - shift, 1)];
        let r = scale.clone();
        let a = q(1, 4);
        let b = if i == 0 { q(1, 3) } else { q(5 + (i % 3), 16) };
        let z0 = q(7, 2) * &scale;
        let z1 = q(17, 4) * &scale;
        let lo = rail(&c[1], &r, &a, &b, &z0, &z1, -1);
        let hi = rail(&c[1], &r, &a, &b, &z0, &z1, 1);
        let curves = circular_crossing_rails(&c, &r, [&lo, &hi]).unwrap();
        for (src, curve) in [&lo, &hi].into_iter().zip(curves) {
            for u in [q(0, 1), q(1, 3), q(3, 7), q(1, 1)] {
                let v = evaluate(&curve, &u);
                let orig = evaluate(src, &u);
                assert_eq!(&v[1] / &v[3], &orig[0] / &orig[2]);
                assert_eq!(&v[2] / &v[3], &z0 + (&z1 - &z0) * &u);
                let x = &v[0] / &v[3] - &c[0];
                let y = &v[1] / &v[3] - &c[1];
                assert_eq!(&x * &x + &y * &y, &r * &r);
                let t = &a + (&b - &a) * &u;
                assert_eq!(x, -&r * (Q::one() - &t * &t) / (Q::one() + &t * &t));
            }
        }
    }
}

#[test]
fn monotone_quadratic_profile_has_a_nonrational_intersection() {
    // q(u)=3/8+(u+u²)/16, represented in degree-two Bernstein.
    let ys = [q(3, 8), q(13, 32), q(1, 2)];
    let build = |s: i64| {
        (0..3)
            .map(|i| {
                [
                    q(4, 1) + q(s, 1) * &ys[i],
                    q(7, 2) + q(3 * i as i64, 8),
                    q(1, 1),
                ]
            })
            .collect::<Vec<_>>()
    };
    let (a, b) = (build(-1), build(1));
    let c = [q(4, 1), q(4, 1)];
    assert_eq!(
        circular_crossing_rails(&c, &q(1, 1), [&a, &b]),
        Err("crossing_rail_requires_new_parameter_or_approximation")
    );
    let mut reversed = a.clone();
    reversed.reverse();
    assert_eq!(
        circular_crossing_rails(&c, &q(1, 1), [&reversed, &b]),
        Err("crossing_unsynchronized_rail")
    );
    assert_eq!(
        circular_crossing_rails(&c, &q(1, 1), [&b, &a]),
        Err("crossing_rail_order_uncertified")
    );
}
