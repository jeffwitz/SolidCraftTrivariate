//! Trivariate continuity, similarity and exterior checks on warped solids.
use solidcraft_trivariate::{
    constraint_system::Ratio, edge_ops::rolling::section::construct, exact::bezier::Q, json::parse,
    nurbs_body::WideNurbsBody,
};
use std::array::from_fn;
fn r(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
fn q(a: i128) -> Q {
    Q::from_integer(a.into())
}
fn stock() -> WideNurbsBody {
    WideNurbsBody::from_json(&parse(include_str!("references/trihedral_saddles.json")).unwrap())
        .unwrap()
}
fn verify(out: &WideNurbsBody) {
    out.validate_structure().unwrap();
    out.validate_interface_orientation().unwrap();
    assert_eq!(out.parents.len(), 8);
    assert_eq!(out.interfaces.len(), 11);
    assert_eq!(out.boundary_regions.len(), 26);
    for (name, count) in [
        ("round/rolling_surface", 2),
        ("round/section_start", 8),
        ("round/section_end", 8),
    ] {
        assert_eq!(
            out.boundary_regions
                .iter()
                .filter(|f| f.feature == name)
                .count(),
            count
        );
    }
}
#[test]
fn saddle_replay_and_refusals() {
    let b = stock();
    let interval = [r(4999, 10000), r(5001, 10000)];
    let run = |x: &WideNurbsBody, rad, op: &str| {
        construct(
            x,
            &x.parents[0].id,
            0,
            [false; 2],
            interval,
            r(rad, 1),
            1,
            2,
            op,
        )
    };
    let before = b.to_json();
    let body = run(&b, 2, "round").unwrap().body;
    verify(&body);
    assert_eq!(
        body,
        WideNurbsBody::from_json(&parse(&body.to_json().to_string()).unwrap()).unwrap()
    );
    assert_eq!(
        body.export_step_wide()
            .unwrap()
            .matches("MANIFOLD_SOLID_BREP(")
            .count(),
        1
    );
    assert!(run(&b, 2, "feature-1").is_err());
    assert!(run(&b, 35, "round").is_err());
    let mut weighted = b.clone();
    weighted.parents[0].controls[7][3] = 2;
    assert!(run(&weighted, 2, "round").is_err());
    assert!(run(&body, 1, "second").is_err());
    assert_eq!(b.to_json(), before);
}

fn generate(start: usize, end: usize) {
    let mut seed = 9739u32 + start as u32;
    for n in start..end {
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed >> 22)
        };
        let d: [_; 3] = from_fn(|_| 36 + next() % 15);
        let s: [_; 3] = from_fn(|_| 1 + next() % 4);
        let mut b = stock();
        for (i, c) in b.parents[0].controls.iter_mut().enumerate() {
            let x: [i128; 3] = from_fn(|k| ((i >> (2 - k)) & 1) as i128);
            for k in 0..3 {
                c[k] = d[k] * x[k] + s[k] * x[(k + 1) % 3] * x[(k + 2) % 3];
            }
        }
        let axis = n % 3;
        let ends = [n & 1 != 0, n & 2 != 0];
        let rad = 2 + next() % 2;
        let u = 3500 + next();
        let station = [r(u - 1, 10000), r(u + 1, 10000)];
        let apply = |body: &WideNurbsBody, scale| {
            construct(
                body,
                &body.parents[0].id,
                axis,
                ends,
                station,
                r(scale * rad, 1),
                1,
                2,
                "round",
            )
            .unwrap_or_else(|e| panic!("generated case {n} failed with {e}"))
            .body
        };
        let body = apply(&b, 1);
        verify(&body);
        let scale = 2 + next() % 5;
        let tr =
            |[x, y, z, w]: [i128; 4]| [scale * z + 3 * w, scale * x - 5 * w, scale * y + 7 * w, w];
        for p in &mut b.parents[0].controls {
            *p = tr(*p);
        }
        let copy = apply(&b, scale);
        assert_eq!(body.interfaces, copy.interfaces);
        assert_eq!(body.boundary_regions, copy.boundary_regions);
        for (a, c) in body.parents.iter().zip(copy.parents) {
            assert_eq!(a.degrees, c.degrees);
            for (&p, h) in a.controls.iter().zip(c.controls) {
                let v = tr(p);
                for k in 0..3 {
                    assert_eq!(q(h[k]) * q(v[3]), q(v[k]) * q(h[3]));
                }
            }
        }
    }
}
#[test]
fn generated_first() {
    generate(0, 17)
}
#[test]
fn generated_middle() {
    generate(17, 34)
}
#[test]
fn generated_last() {
    generate(34, 50)
}
