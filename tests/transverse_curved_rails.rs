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

// The two controls describing a position in the pocket frame are transformed
// here independently of the coordinates used by the kernel. Cycle the frame
// in space, including an oblique rational rotation around the cylinder axis.
fn world(x: Q, y: Q, z: Q, cycle: usize) -> [Q; 3] {
    let mut p = [q(3, 5) * &x - q(4, 5) * &y, q(4, 5) * x + q(3, 5) * y, z];
    p.rotate_left(cycle);
    p
}

fn verify(center: &[Q; 2], r: &Q, rails: [&[[Q; 3]]; 2], range: [&Q; 2], z: [&Q; 2], cycle: usize) {
    let curves = circular_crossing_rails(center, r, rails).unwrap();
    let [a, b] = range;
    for (i, curve) in curves.iter().enumerate() {
        // Evaluate both homogeneous polynomials and compare against an
        // independent half-angle parametrization (including u=1/3).
        for k in 0..=6 {
            let u = q(k, 6);
            let [x, y, h, w] = evaluate(curve, &u);
            let input = evaluate(rails[i], &u);
            assert_eq!(&y * &input[2], &w * &input[0]);
            assert_eq!(&h * &input[2], &w * &input[1]);
            let t = a + (b - a) * &u;
            let s = r / (Q::one() + &t * &t);
            let dx = &s * (&t * &t - Q::one());
            let dy = q(if i == 0 { -2 } else { 2 }, 1) * t * s;
            let expected = world(
                &center[0] + dx,
                &center[1] + dy,
                z[0] + (z[1] - z[0]) * u,
                cycle,
            );
            assert_eq!(world(x / &w, y / &w, h / &w, cycle), expected);
        }
    }
}

#[test]
fn exact_generated_pairs_and_transformed_frames() {
    let mut seed = 0x71936d9_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let a = q(1 + (seed >> 48) as i64 % 8, 32);
        let b = q(10 + (seed >> 40) as i64 % 15, 32);
        for (shift, scale, cycle) in [(0, q(1, 1), 0), (-11, q(2, 3), 1), (17, q(7, 3), 2)] {
            let center = [q(4 + shift, 1), q(4 - shift, 1)];
            let r = q(i + 1, 13) * &scale;
            let z0 = q(7, 2) * &scale + q(shift, 1);
            let z1 = &z0 + q(3, 4) * scale;
            let lo = rail(&center[1], &r, &a, &b, &z0, &z1, -1);
            let mut hi = rail(&center[1], &r, &a, &b, &z0, &z1, 1);
            for x in hi.iter_mut().flatten() {
                *x *= q(i + 2, 3);
            }
            verify(&center, &r, [&lo, &hi], [&a, &b], [&z0, &z1], cycle);
        }
    }
}

#[test]
fn the_closed_profile_regression_as_drawn_on_the_negative_y_sketch() {
    use solidcraft_trivariate::json;
    let data = json::parse(include_str!(
        "regressions/transverse_profile/crossing_curved_rails.json"
    ))
    .unwrap();
    let entities = data.field("nurbs_entities").unwrap().items().unwrap();
    let read = |i: usize| {
        entities[i]
            .field("controls")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|p| {
                let p = p.items().unwrap();
                let n = |k: usize| q(p[k].number().unwrap(), 1);
                [-n(0), n(1), n(2)]
            })
            .collect::<Vec<_>>()
    };
    let mut hi = read(3);
    hi.reverse();
    for (shift, s, cycle) in [(0, q(1, 1), 0), (-12, q(4, 5), 1), (18, q(5, 2), 2)] {
        let translate = |v: &[[Q; 3]]| {
            v.iter()
                .map(|[y, z, w]| [y * &s + q(shift, 1) * w, z * &s, w.clone()])
                .collect::<Vec<_>>()
        };
        let center = [q(4, 1) * &s, q(4, 1) * &s + q(shift, 1)];
        verify(
            &center,
            &s,
            [&translate(&read(1)), &translate(&hi)],
            [&q(1, 4), &q(1, 3)],
            [&(q(7, 2) * &s), &(q(17, 4) * &s)],
            cycle,
        );
    }
}

#[test]
fn degree_and_gauge_are_not_identity_and_invalid_pairs_do_not_publish() {
    let a = [[q(-3, 1), q(0, 1), q(1, 1)], [q(-3, 1), q(2, 1), q(1, 1)]];
    let b = [
        [q(6, 1), q(0, 1), q(2, 1)],
        [q(6, 1), q(2, 1), q(2, 1)],
        [q(6, 1), q(4, 1), q(2, 1)],
    ];
    let lift =
        |l: &[[Q; 3]], h: &[[Q; 3]]| circular_crossing_rails(&[q(0, 1), q(0, 1)], &q(5, 1), [l, h]);
    let saved = lift(&a, &b).unwrap();
    for curve in &saved {
        assert_eq!(curve.len(), 3);
        assert!(curve.iter().all(|p| p[0] == q(-4, 1)));
    }
    let mut tangent = a.clone();
    tangent[1][0] = q(-5, 1);
    assert_eq!(
        lift(&tangent, &b),
        Err("crossing_rail_outside_open_semicircle")
    );
    let mut bad = b.clone();
    bad[1][2] = q(0, 1);
    assert_eq!(lift(&a, &bad), Err("crossing_invalid_rail_weights"));
    let mut hidden = b.clone();
    hidden[1][2] = q(-1, 4);
    let higher = vec![[q(-3, 1), q(0, 1), q(1, 1)]; 4];
    assert_eq!(lift(&higher, &hidden), Err("crossing_invalid_rail_weights"));
    assert_eq!(lift(&a, &a), Err("crossing_rail_order_uncertified"));
    let (mut down, mut up) = (a.clone(), b.clone());
    down.reverse();
    up.reverse();
    assert_eq!(lift(&down, &up), Err("crossing_rail_order_uncertified"));
    assert_eq!(lift(&a, &[]), Err("crossing_invalid_rail"));
    assert_eq!(saved, lift(&a, &b).unwrap());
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
