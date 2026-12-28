//! Independent rolling contacts on genuinely skew supports.
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::rolling::{certify, ContactArc},
    exact::bezier::Q,
    json::parse,
    nurbs_body::WideNurbsBody,
};
use std::array::from_fn;
fn r(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
fn q(a: i128, b: i128) -> Q {
    Q::new(a.into(), b.into())
}
fn stock() -> WideNurbsBody {
    WideNurbsBody::from_json(&parse(include_str!("references/trihedral_saddles.json")).unwrap())
        .unwrap()
}
fn inside(t: &[Q; 2], p: Q) {
    assert!(t[0] <= p && p <= t[1]);
}
fn param(a: i128) -> [Ratio; 2] {
    [r(a * 10000 - 1, 20000), r(a * 10000 + 1, 20000)]
}
fn check(arc: &ContactArc) {
    assert!(arc.contraction < q(1, 1));
    for f in &arc.parameters {
        for [lo, hi] in f {
            assert!(q(0, 1) < *lo && lo <= hi && *hi < q(1, 1));
        }
    }
}
#[test]
fn saddle() {
    let b = stock();
    for k in 0..3 {
        for upper in [[false, false], [false, true], [true, false], [true, true]] {
            let arc = certify(&b, &b.parents[0].id, k, upper, param(1), r(2, 1)).unwrap();
            check(&arc);
        }
    }
}
#[test]
fn known_contact_on_weighted_faces() {
    // F=(L*u,L*v+a*(2u-1)*(w-R/L),L*w+b*(2u-1)*(v-R/L)).
    // At u=1/2, the sections v=R/L and w=R/L have normals
    // parallel to the coordinate axes. Warp u by a projective map.
    let mut stock = stock();
    let (length, radius) = (40_i128, 2_i128);
    for (i, p) in stock.parents[0].controls.iter_mut().enumerate() {
        let [u, v, w] = from_fn(|k| ((i >> (2 - k)) & 1) as i128);
        let weight = length * (24 + u);
        *p = [
            weight * length * u,
            weight * length * v + (24 + u) * 3 * (2 * u - 1) * (length * w - radius),
            weight * length * w + (24 + u) * 5 * (2 * u - 1) * (length * v - radius),
            weight,
        ];
    }
    let arc = certify(
        &stock,
        &stock.parents[0].id,
        0,
        [false; 2],
        [r(23999, 49000), r(24001, 49000)],
        r(radius, 1),
    )
    .unwrap();
    check(&arc);
    for face in &arc.parameters {
        inside(&face[0], q(24, 49));
        inside(&face[1], q(1, 20));
    }
    for i in 0..3 {
        inside(&arc.centers[i], q([20, 2, 2][i], 1));
        inside(&arc.touches[0][i], q([20, 2, 0][i], 1));
        inside(&arc.touches[1][i], q([20, 0, 2][i], 1));
    }
}

#[test]
fn seeded_motions_and_sizes() {
    let mut seed = 17327u32;
    for n in 0..50 {
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed >> 22)
        };
        let d: [_; 3] = from_fn(|_| 36 + next() % 21);
        let s: [_; 3] = from_fn(|_| 1 + next() % 4);
        let mut b = stock();
        for (i, c) in b.parents[0].controls.iter_mut().enumerate() {
            let w = 500 + next() % 4;
            let x: [i128; 3] = from_fn(|k| ((i >> (2 - k)) & 1) as i128);
            for k in 0..3 {
                c[k] = w * (d[k] * x[k] + s[k] * x[(k + 1) % 3] * x[(k + 2) % 3]);
            }
            c[3] = w;
        }
        let axis = n % 3;
        let upper = [n & 1 != 0, n & 2 != 0];
        let radius = 1 + next() % 4;
        let u = 3500 + next();
        let stations = [r(u - 1, 10000), r(u + 1, 10000)];
        let apply = |body: &WideNurbsBody, scale| {
            certify(
                body,
                &body.parents[0].id,
                axis,
                upper,
                stations,
                r(radius * scale, 1),
            )
            .unwrap()
        };
        let proof = apply(&b, 1);
        check(&proof);
        let scale = 2 + next() % 11;
        for c in &mut b.parents[0].controls {
            let [x, y, z, w] = *c;
            *c = [scale * z + 3 * w, scale * x - 5 * w, scale * y + 7 * w, w];
        }
        let copy = apply(&b, scale);
        assert_eq!(copy.parameters, proof.parameters);
        assert_eq!(copy.contraction, proof.contraction);
        for k in 0..3 {
            let transform = |x: Q| q(scale, 1) * x + q([3, -5, 7][k], 1);
            assert_eq!(
                copy.centers[k],
                proof.centers[(k + 2) % 3].clone().map(transform)
            );
            for f in 0..2 {
                assert_eq!(
                    copy.touches[f][k],
                    proof.touches[f][(k + 2) % 3].clone().map(transform)
                );
            }
        }
    }
}

#[test]
fn reject_too_large_external_folded_and_ambiguous() {
    let mut b = stock();
    for (i, p) in b.parents[0].controls.iter_mut().enumerate() {
        *p = [
            40 * ((i >> 2) as i128),
            30 * (((i >> 1) & 1) as i128),
            20 * ((i & 1) as i128),
            1,
        ];
    }
    let old = b.to_json();
    let check = |x: &WideNurbsBody, axis, span, rad| {
        certify(x, &x.parents[0].id, axis, [false; 2], span, r(rad, 1))
    };
    let end = check(&b, 0, [r(99, 4000), r(101, 4000)], 2).unwrap_err();
    assert!(end.contains("another wall"));
    assert!(check(&b, 0, param(1), 12).is_err());
    assert!(check(&b, 0, param(1), 0).is_err());
    assert!(check(&b, 0, [r(1, 4), r(1, 4)], 1).is_err());
    assert!(check(&b, 0, [r(1, 8), r(7, 8)], 1).is_err());
    assert!(check(&b, 3, param(1), 1).is_err());
    let mut folded = b.clone();
    folded.parents[0].controls[7][2] = -20;
    assert!(check(&folded, 0, param(1), 1).is_err());
    assert_eq!(b.to_json(), old);
}

#[test]
fn continuous_saddle_arc() {
    use solidcraft_trivariate::edge_ops::rolling::certify_path;
    let b = stock();
    let path = |n| {
        certify_path(
            &b,
            &b.parents[0].id,
            0,
            [false; 2],
            [r(49, 100), r(51, 100)],
            r(2, 1),
            n,
        )
    };
    assert!(path(0).is_err());
    assert!(path(1).is_err());
    let arcs = path(16).unwrap();
    assert_eq!(arcs[0].parameters[0][0][0], q(49, 100));
    assert_eq!(arcs.last().unwrap().parameters[0][0][1], q(51, 100));
    for pair in arcs.windows(2) {
        assert_eq!(pair[0].parameters[0][0][1], pair[1].parameters[0][0][0]);
        for k in 0..3 {
            let (a, b) = (&pair[0].centers[k], &pair[1].centers[k]);
            assert!(a[1] >= b[0] && b[1] >= a[0]);
        }
    }
}

#[test]
fn oblique_rotation_of_a_quadratic_edge() {
    use solidcraft_trivariate::edge_ops::rolling::certify_path;
    let mut b = stock();
    b.parents[0] = b.parents[0].elevate_degree(0, 2).unwrap();
    // Bend the shared edge and tilt the two surfaces along its length.
    for h in &mut b.parents[0].controls[4..8] {
        h[1] += h[3];
        h[2] -= h[3];
    }
    let solve = |b: &WideNurbsBody| {
        certify_path(
            b,
            &b.parents[0].id,
            0,
            [false; 2],
            [r(499, 1000), r(501, 1000)],
            r(2, 1),
            2,
        )
        .unwrap()
    };
    let before = solve(&b);
    // Rational 3-4-5 rotation, with translation. The old and new
    // Cartesian bounding boxes need not be images of each other.
    for h in &mut b.parents[0].controls {
        let [x, y, z, w] = *h;
        *h = [
            3 * x - 4 * y + 15 * w,
            4 * x + 3 * y - 10 * w,
            5 * z + 35 * w,
            5 * w,
        ];
    }
    for (a, c) in before.into_iter().zip(solve(&b)) {
        assert_eq!(a.contraction, c.contraction);
        assert_eq!(a.parameters, c.parameters);
    }
}
