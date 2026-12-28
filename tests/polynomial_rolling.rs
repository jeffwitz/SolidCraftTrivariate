//! Two non-ruled walls and a curved common edge. Independent support equations.
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::rolling::section::{construct, smooth},
    exact::bezier::Q,
    json::parse,
    nurbs_body::WideNurbsBody,
};
fn r(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
fn q(a: i128) -> Q {
    Q::from_integer(a.into())
}
fn stock() -> WideNurbsBody {
    WideNurbsBody::from_json(&parse(include_str!("references/rolling_domes.json")).unwrap())
        .unwrap()
}
fn analytic(b: &WideNurbsBody) {
    // At fixed v or w the other transverse parameter can be recovered
    // directly from the Cartesian position, including on the far walls.
    let mut counts = [0; 4];
    for f in &b.boundary_regions {
        if f.feature.starts_with("roll/") {
            continue;
        }
        let p = b.parent(&f.region.parent_id).unwrap();
        for n in [1, 2, 3] {
            let mut uvw = [r(n, 4), r(2, 5), r(3, 5)];
            uvw[f.region.axis] = r(f.region.upper as i128, 1);
            let [x, y, z] = p.evaluate(uvw).unwrap().point;
            let u = x / q(40);
            let h = &u * (q(1) - &u);
            let y = y - q(2) * &h;
            let z = z - q(4) * &h;
            let v = &y / q(36);
            let w = &z / q(32);
            let side = [&y - q(2) * &w * (q(1) - &w), &z - q(2) * &v * (q(1) - &v)];
            let id = [
                side[0] == q(0),
                side[0] == q(36),
                side[1] == q(0),
                side[1] == q(32),
            ]
            .iter()
            .position(|&x| x)
            .expect("wall left the analytic support");
            counts[id] += 1;
        }
    }
    assert!(counts.iter().all(|n| *n > 0));
}

#[test]
fn curved_walls_and_limits() {
    let b = stock();
    let before = b.to_json();
    let interval = [r(4999, 10000), r(5001, 10000)];
    let run = |s: &WideNurbsBody| {
        construct(
            s,
            &s.parents[0].id,
            0,
            [false; 2],
            interval,
            r(2, 1),
            1,
            1,
            "roll",
        )
    };
    let out = run(&b).unwrap().body;
    analytic(&out);
    assert_eq!(
        out,
        WideNurbsBody::from_json(&parse(&out.to_json().to_string()).unwrap()).unwrap()
    );
    assert_eq!(
        out.export_step_wide()
            .unwrap()
            .matches("MANIFOLD_SOLID_BREP(")
            .count(),
        1
    );
    let joined = smooth(
        &b,
        &b.parents[0].id,
        0,
        [false; 2],
        interval,
        r(2, 1),
        1,
        2,
        "roll",
    )
    .unwrap()
    .body;
    analytic(&joined);
    assert_eq!(joined.parents.len(), 8);
    let mut other = b.clone();
    other.parents[0].controls[13][3] = 2;
    assert!(run(&other).is_err());
    let mut folded = b.clone();
    folded.parents[0].controls[13][0] = -1000;
    assert!(run(&folded).is_err());
    assert_eq!(before, b.to_json());
}
fn generate(start: usize, end: usize) {
    let mut seed = 0xade17u32 + start as u32;
    for n in start..end {
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed >> 22)
        };
        let d = [20 + next() % 6, 18 + next() % 6, 16 + next() % 6];
        let f = [
            1 + next() % 2,
            1 + next() % 2,
            1 + next() % 2,
            1 + next() % 2,
        ];
        let mut b = stock();
        for (i, c) in b.parents[0].controls.iter_mut().enumerate() {
            let [x, y, z] = [(i / 9) as i128, ((i / 3) % 3) as i128, (i % 3) as i128];
            let h = |u: i128| u * (2 - u);
            *c = [
                x * d[0],
                y * d[1] + f[0] * h(x) + f[1] * h(z),
                z * d[2] + f[2] * h(x) + f[3] * h(y),
                1,
            ];
        }
        let u = 4500 + next();
        let ends = [n & 1 != 0, n & 2 != 0];
        let apply = |s: &WideNurbsBody, scale| {
            construct(
                s,
                &s.parents[0].id,
                n % 3,
                ends,
                [r(u - 1, 10000), r(u + 1, 10000)],
                r(2 * scale, 1),
                1,
                1,
                "roll",
            )
            .unwrap_or_else(|e| panic!("seed {n}: {e}"))
            .body
        };
        let primary = apply(&b, 1);
        let scale = 2 + next() % 3;
        let transform =
            |[x, y, z, w]: [i128; 4]| [scale * z + 3 * w, scale * x - 5 * w, scale * y + 7 * w, w];
        for p in &mut b.parents[0].controls {
            *p = transform(*p)
        }
        let copy = apply(&b, scale);
        assert_eq!(primary.interfaces, copy.interfaces);
        assert_eq!(primary.boundary_regions, copy.boundary_regions);
        for (a, c) in primary.parents.iter().zip(copy.parents) {
            assert_eq!(a.degrees, c.degrees);
            for (&p, h) in a.controls.iter().zip(c.controls) {
                let [x, y, z, w] = p.map(q);
                let v = [
                    q(scale) * z + q(3) * &w,
                    q(scale) * x - q(5) * &w,
                    q(scale) * y + q(7) * &w,
                ];
                for k in 0..3 {
                    assert_eq!(q(h[k]) * &w, &v[k] * q(h[3]))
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
