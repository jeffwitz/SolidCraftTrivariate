//! Independent boundary, tangency, similarity and circular distance oracles.
use num_traits::Zero;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::rolling::envelope::{construct, Envelope},
    exact::bezier::{evaluate, evaluate_tensor, Q},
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
fn sample(f: &Envelope, u: Q, t: Q) -> ([Q; 3], [Q; 3]) {
    let (h, d) = evaluate_tensor(
        [f.degrees[0], f.degrees[1], 0],
        &f.controls,
        &[u, t, Q::zero()],
    )
    .unwrap();
    let x = from_fn(|k| &h[k] / &h[3]);
    let v = from_fn(|k| &d[1][k] - &x[k] * &d[1][3]);
    (x, v)
}
fn coincident(b: &WideNurbsBody, f: &Envelope, k: usize, end: [bool; 2]) {
    let stock = &b.parents[0];
    let h: Vec<_> = stock.controls.iter().map(|c| c.map(|x| q(x, 1))).collect();
    for i in 0..2 {
        let side = (k + 1 + i) % 3;
        let mut uvw = from_fn(|_| q(end[1 - i] as i128, 1));
        let u = q(3, 8);
        let [a, v] = evaluate(&f.trims[i], &u);
        uvw[k] = a;
        uvw[side] = v;
        let (p, d) = evaluate_tensor(stock.degrees, &h, &uvw).unwrap();
        let (x, tangent) = sample(f, u, q(i as i128, 1));
        let derivative = |j: usize| from_fn(|l| &d[j][l] - &x[l] * &d[j][3]);
        assert_eq!(x, from_fn(|j| &p[j] / &p[3]));
        let a: [Q; 3] = derivative(k);
        let b = derivative(side);
        let volume: Q = (0..3)
            .map(|j| {
                let (r, s) = ((j + 1) % 3, (j + 2) % 3);
                &tangent[j] * (&a[r] * &b[s] - &a[s] * &b[r])
            })
            .sum();
        assert!(volume.is_zero());
    }
}

#[test]
fn weighted_trim_and_near_misses() {
    let mut b = stock();
    for (i, p) in b.parents[0].controls.iter_mut().enumerate() {
        for x in p {
            *x *= 1000 + i as i128;
        }
    }
    let old = b.to_json();
    let narrow = [r(4999, 10000), r(5001, 10000)];
    let run =
        |d, station, n| construct(&b, &b.parents[0].id, 0, [false; 2], station, r(2, 1), n, d);
    let e = run(2, narrow, 1).unwrap();
    coincident(&b, &e, 0, [false; 2]);
    assert!(run(0, narrow, 1).is_err());
    assert!(run(1, [r(1, 5), r(4, 5)], 1).is_err());
    assert!(run(2, narrow, 0).is_err());
    assert_eq!(old, b.to_json());
}
#[test]
fn analytic_cylinder() {
    let mut b = stock();
    for (i, p) in b.parents[0].controls.iter_mut().enumerate() {
        *p = [
            40 * ((i >> 2) as i128),
            30 * (((i >> 1) & 1) as i128),
            20 * ((i & 1) as i128),
            1,
        ];
    }
    let arc = construct(
        &b,
        &b.parents[0].id,
        0,
        [false; 2],
        [r(499, 1000), r(501, 1000)],
        r(2, 1),
        2,
        3,
    )
    .unwrap();
    let radius = q(2, 1);
    let max = &arc.max_deviation_mm;
    for i in 0..=12 {
        let ([x, y, z], _) = sample(&arc, q(1, 2), q(i, 12));
        let dy = &radius - y;
        let dz = &radius - z;
        let d2 = &dy * &dy + &dz * &dz;
        assert!(dy >= -max && dz >= -max);
        assert!(d2 >= (&radius - max) * (&radius - max) && d2 <= (&radius + max) * (&radius + max));
        assert_eq!(x, q(20, 1));
    }
}
#[test]
fn generated_junctions() {
    let mut seed = 19597u32;
    for n in 0..50 {
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed >> 22)
        };
        let d: [_; 3] = from_fn(|_| 36 + next() % 21);
        let s: [_; 3] = from_fn(|_| 1 + next() % 4);
        let mut b = stock();
        for (i, c) in b.parents[0].controls.iter_mut().enumerate() {
            let x: [i128; 3] = from_fn(|k| ((i >> (2 - k)) & 1) as i128);
            for k in 0..3 {
                c[k] = d[k] * x[k] + s[k] * x[(k + 1) % 3] * x[(k + 2) % 3];
            }
        }
        let axis = n % 3;
        let end = [n & 1 != 0, n & 2 != 0];
        let rad = 2 + next() % 3;
        let u = 3500 + next();
        let station = [r(u - 1, 10000), r(u + 1, 10000)];
        let apply = |body: &WideNurbsBody, scale| {
            construct(
                body,
                &body.parents[0].id,
                axis,
                end,
                station,
                r(scale * rad, 1),
                1,
                2,
            )
            .unwrap()
        };
        let arc = apply(&b, 1);
        coincident(&b, &arc, axis, end);
        let scale = 2 + next() % 5;
        let tr =
            |[x, y, z, w]: [i128; 4]| [scale * z + 3 * w, scale * x - 5 * w, scale * y + 7 * w, w];
        for p in &mut b.parents[0].controls {
            *p = tr(*p);
        }
        let copy = apply(&b, scale);
        assert_eq!(arc.trims, copy.trims);
        assert_eq!(arc.max_deviation_mm * q(scale, 1), copy.max_deviation_mm);
        for (a, c) in arc.controls.iter().zip(copy.controls) {
            for k in 0..3 {
                assert_eq!(
                    c[k],
                    &a[(k + 2) % 3] * q(scale, 1) + &a[3] * q([3, -5, 7][k], 1)
                );
            }
        }
    }
}
