//! Retained geometry is the image of the whole planar partition.
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::trihedral::{chamfer, mapped_junction},
    exact::bezier::Q,
    json::parse,
    nurbs_body::WideNurbsBody,
};
use std::array::from_fn;

fn stock() -> WideNurbsBody {
    WideNurbsBody::from_json(&parse(include_str!("references/trihedral_saddles.json")).unwrap())
        .unwrap()
}
fn r(x: i128, y: i128) -> Ratio {
    Ratio::new(x, y).unwrap()
}
fn q(x: i128) -> Q {
    Q::from_integer(x.into())
}
fn cut(b: &WideNurbsBody) -> WideNurbsBody {
    mapped_junction(
        b,
        &b.parents[0].id,
        [false; 3],
        [5, 6, 4].map(|i| r(1, i)),
        "junction",
    )
    .unwrap()
}
#[test]
fn polynomial_saddles_and_exact_parameter_composition() {
    let b = stock();
    let mut unit = b.clone();
    for (i, c) in unit.parents[0].controls.iter_mut().enumerate() {
        let i = i as i128;
        *c = [i >> 2, (i >> 1) & 1, i & 1, 1];
    }
    let old = b.to_json();
    let image = cut(&b);
    assert_eq!(b.to_json(), old);
    let chart = chamfer(
        &unit,
        &unit.parents[0].id,
        [false; 3],
        [5, 6, 4].map(|i| r(1, i)),
        "junction",
    )
    .unwrap();
    assert_eq!(image.interfaces, chart.interfaces);
    assert_eq!(image.boundary_regions, chart.boundary_regions);
    assert_eq!(image.parents.len(), 20);
    for (p, a) in image.parents.iter().zip(&chart.parents) {
        for t in [[r(2, 7), r(4, 9), r(1, 3)], [r(1, 1), r(0, 1), r(1, 2)]] {
            let [u, v, w] = a.evaluate(t).unwrap().point;
            let xyz = [
                q(42) * &u + q(5) * &v * &w,
                q(36) * &v + q(4) * &w * &u,
                q(30) * &w + q(6) * &u * &v,
            ];
            assert_eq!(p.evaluate(t).unwrap().point, xyz);
        }
    }
    assert_eq!(
        image,
        WideNurbsBody::from_json(&parse(&image.to_json().to_string()).unwrap()).unwrap()
    );
    assert_eq!(
        image
            .export_step_wide()
            .unwrap()
            .matches("MANIFOLD_SOLID_BREP(")
            .count(),
        1
    );
}

#[test]
fn curved_rational_nets_and_similarity_copies() {
    let mut seed = 3519u32;
    for n in 0..50 {
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed >> 22)
        };
        let d: [_; 3] = from_fn(|_| 36 + next() % 21);
        let s: [_; 3] = from_fn(|_| 1 + next() % 6);
        let fractions = from_fn(|_| r(1, 4 + next() % 4));
        let upper = from_fn(|i| n & (1 << i) != 0);
        let mut b = stock();
        for (i, c) in b.parents[0].controls.iter_mut().enumerate() {
            let w = 100 + next() % 5;
            let x: [i128; 3] = from_fn(|k| ((i >> (2 - k)) & 1) as i128);
            for k in 0..3 {
                c[k] = w * (d[k] * x[k] + s[k] * x[(k + 1) % 3] * x[(k + 2) % 3]);
            }
            c[3] = w;
        }
        let apply = |body: &WideNurbsBody| {
            mapped_junction(body, &body.parents[0].id, upper, fractions, "cut").unwrap()
        };
        let image = apply(&b);
        let k = 2 + next() % 8;
        let change = |[x, y, z, w]: [i128; 4]| [k * z + 3 * w, k * x - 31 * w, k * y + 21 * w, w];
        for c in &mut b.parents[0].controls {
            *c = change(*c);
        }
        let copy = apply(&b);
        assert_eq!(image.interfaces, copy.interfaces);
        assert_eq!(image.boundary_regions, copy.boundary_regions);
        for (p, t) in image.parents.iter().zip(&copy.parents) {
            assert_eq!((p.degrees, &p.knots), (t.degrees, &t.knots));
            for (&a, b) in p.controls.iter().zip(&t.controls) {
                let v = change(a);
                for i in 0..3 {
                    assert_eq!(q(v[i]) * q(b[3]), q(b[i]) * q(v[3]));
                }
            }
        }
    }
}
#[test]
fn higher_degree_and_interior_knots() {
    let mut b = stock();
    let a = cut(&b);
    b.parents[0] = b.parents[0]
        .elevate_degree(1, 2)
        .unwrap()
        .insert_knot(0, r(1, 2), 1)
        .unwrap();
    let refined = cut(&b);
    assert!(refined
        .parents
        .iter()
        .any(|v| (0..3).any(|k| v.shape[k] > v.degrees[k] + 1)));
    for (p, t) in a.parents.iter().zip(&refined.parents) {
        let x = [r(3, 8); 3];
        assert_eq!(p.evaluate(x).unwrap().point, t.evaluate(x).unwrap().point);
    }
}
#[test]
fn no_silent_metric_substitution_or_invalid_map() {
    let b = stock();
    let id = &b.parents[0].id;
    let f = [r(1, 5); 3];
    let low = [false; 3];
    assert!(chamfer(&b, id, low, f, "cut").is_err());
    for r0 in [r(-1, 5), r(0, 1), r(1, 1), r(3, 2)] {
        assert!(mapped_junction(&b, id, low, [r0, f[1], f[2]], "cut").is_err());
    }
    assert!(mapped_junction(&b, id, low, f, "feature-1").is_err());
    assert!(mapped_junction(&b, "unknown", low, f, "cut").is_err());
    let mut folded = b.clone();
    folded.parents[0].controls[7][0] = -20;
    let mut split = b.clone();
    split.parents[0] = split.parents[0].insert_knot(0, r(1, 10), 1).unwrap();
    for body in [folded, split] {
        let old = body.to_json();
        assert!(mapped_junction(&body, id, low, f, "cut").is_err());
        assert_eq!(body.to_json(), old);
    }
}
