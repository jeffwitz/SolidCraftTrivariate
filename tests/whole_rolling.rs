//! Intersections with the original end surfaces, including contact
//! stations beyond the source interval.
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::rolling::whole::{construct, fit, Path},
    exact::bezier::Q,
    json::parse,
    nurbs_body::WideNurbsBody,
};
use std::array::from_fn;
fn stock(s: &str) -> WideNurbsBody {
    WideNurbsBody::from_json(&parse(s).unwrap()).unwrap()
}
const SADDLE: &str = include_str!("references/trihedral_saddles.json");
const DOMES: &str = include_str!("references/rolling_domes.json");
fn r(n: i128) -> Ratio {
    Ratio::new(n, 1).unwrap()
}
fn path(b: &WideNurbsBody, k: usize, end: [bool; 2], radius: i128) -> Path {
    let path = fit(b, &b.parents[0].id, k, end, r(radius), [2, 8]).unwrap();
    assert!(path.max_deviation_mm <= Q::new(1.into(), 1000.into()));
    let c = path.patches().collect::<Vec<_>>();
    for (i, p) in c.iter().enumerate() {
        for d in 0..2 {
            let (j, step) = if d == 0 { (i + 8, 4) } else { (i + 1, 1) };
            for a in 0..4 {
                let t = if d == 0 { a } else { 4 * a };
                if d == 1 && i % 8 == 0 {
                    assert_eq!((p[t][1], p[t + 1][1]), (0., 0.))
                }
                if d == 1 && i % 8 == 7 {
                    assert_eq!((p[t + 2][0], p[t + 3][0]), (0., 0.));
                    continue;
                }
                if j >= c.len() {
                    continue;
                }
                assert_eq!(p[t + 3 * step], c[j][t]);
                for h in 0..2 {
                    assert_eq!(2. * c[j][t][h], p[t + 2 * step][h] + c[j][t + step][h]);
                }
            }
        }
    }
    path
}
fn moved(b: &WideNurbsBody) -> WideNurbsBody {
    let mut m = b.clone();
    for h in &mut m.parents[0].controls {
        let [x, y, z, w] = *h;
        *h = [2 * z + 997 * w, 2 * x - 551 * w, 2 * y + 75 * w, w];
    }
    m
}
#[test]
fn original_ends() {
    for s in [SADDLE, DOMES] {
        let b = stock(s);
        let a = path(&b, 0, [false; 2], 2);
        let m = path(&moved(&b), 0, [false; 2], 4);
        assert!(a.patches().eq(m.patches()));
    }
}
#[test]
fn planar_radius() {
    let mut b = stock(SADDLE);
    for (j, h) in b.parents[0].controls.iter_mut().enumerate() {
        let [u, v, w] = from_fn(|k| ((j >> (2 - k)) & 1) as i128);
        *h = [40 * u, 30 * v, 20 * w, 1];
    }
    compare(
        &rounded(&b, 0, [false; 2], 2),
        &rounded(&moved(&b), 0, [false; 2], 4),
    );
    for scale in [1, 2] {
        let body = if scale == 1 { b.clone() } else { moved(&b) };
        let p = path(&body, 0, [false; 2], 2 * scale);
        use num_traits::ToPrimitive;
        for net in p.patches() {
            for row in net.chunks_exact(4) {
                for i in 0..=16 {
                    let z = i as f64 / 16.;
                    let h = 1. - z;
                    let value = |k: usize| {
                        [h * h * h, 3. * h * h * z, 3. * h * z * z, z * z * z]
                            .into_iter()
                            .zip(row)
                            .map(|(w, c)| w * c[k])
                            .sum::<f64>()
                    };
                    let rad = (30. * value(0) - 2.).hypot(20. * value(1) - 2.);
                    assert!((rad - 2.).abs() * scale as f64 <= p.max_deviation_mm.to_f64().unwrap())
                }
            }
        }
    }
}
fn each_stock(check: impl Fn(&WideNurbsBody, usize, [bool; 2])) {
    let mut seed = 0x5ca1e_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i128
    };
    for n in 0..50 {
        let mut b = stock(SADDLE);
        let lengths: [_; 3] = from_fn(|_| 36 + next() % 10);
        let warp: [_; 3] = from_fn(|_| 1 + next() % 3);
        for (j, h) in b.parents[0].controls.iter_mut().enumerate() {
            let p: [_; 3] = from_fn(|k| ((j >> (2 - k)) & 1) as i128);
            for k in 0..3 {
                h[k] = lengths[k] * p[k] + warp[k] * p[(k + 1) % 3] * p[(k + 2) % 3]
            }
            h[3] = 1
        }
        let ends = [n & 1 != 0, n & 2 != 0];
        check(&b, n % 3, ends);
    }
}
#[test]
fn generated() {
    each_stock(|b, k, ends| {
        let a = path(b, k, ends, 1);
        let m = path(&moved(b), k, ends, 2);
        assert!(a.patches().eq(m.patches()));
    })
}
#[test]
fn no_fallback_to_a_short_section() {
    let b = stock(SADDLE);
    let id = &b.parents[0].id;
    let prior = b.to_json().to_string();
    for (radius, spans) in [
        (0, [2, 8]),
        (1, [0, 8]),
        (1, [2, 7]),
        (2, [1, 2]),
        (22, [2, 8]),
    ] {
        assert!(fit(&b, id, 0, [false; 2], r(radius), spans).is_err());
    }
    let mut bad = b.clone();
    bad.parents[0].controls[7][0] += 1;
    assert!(fit(&bad, id, 0, [false; 2], r(2), [2, 8]).is_err());
    let mut weighted = b.clone();
    weighted.parents[0].controls[7][3] += 1;
    assert!(fit(&weighted, id, 0, [false; 2], r(2), [2, 8]).is_err());
    assert_eq!(b.to_json().to_string(), prior);
}
fn rounded(b: &WideNurbsBody, k: usize, end: [bool; 2], radius: i128) -> WideNurbsBody {
    let result = construct(b, &b.parents[0].id, k, end, r(radius), [2, 8], "round").unwrap();
    let out = result.body;
    assert_eq!((out.parents.len(), out.interfaces.len()), (8, 11));
    assert_eq!(
        out.boundary_regions
            .iter()
            .filter(|f| f.feature == "round/rolling_surface")
            .count(),
        2
    );
    for f in &b.boundary_regions {
        let n = out
            .boundary_regions
            .iter()
            .filter(|g| g.feature == f.feature && g.lineage == f.lineage)
            .count();
        if f.region.axis == k {
            assert_eq!(n, out.parents.len())
        } else {
            assert!(n > 0)
        }
    }
    out
}

fn q(n: i128) -> Q {
    Q::from_integer(n.into())
}

fn compare(b: &WideNurbsBody, m: &WideNurbsBody) {
    for (a, c) in b.parents.iter().zip(&m.parents) {
        assert_eq!(a.knots, c.knots);
        assert_eq!(a.shape, c.shape);
        for (&[x, y, z, w], &[u, v, t, s]) in a.controls.iter().zip(&c.controls) {
            for (p, r, d) in [(x, v, -551), (y, t, 75), (z, u, 997)] {
                assert_eq!((q(p) * q(2) + q(w) * q(d)) * q(s), q(r) * q(w));
            }
        }
    }
}

#[test]
fn generated_solids() {
    each_stock(|b, k, ends| {
        let a = rounded(b, k, ends, 1);
        let m = rounded(&moved(b), k, ends, 2);
        compare(&a, &m);
    })
}

// Invert the two transverse coordinates on each of the six original
// analytic faces. Check the remaining equation in exact rationals.
fn on_face(domes: bool, k: usize, high: bool, p: [Q; 3]) {
    let c = q(high as i128);
    if domes {
        let [x, y, z] = p;
        let u = x / q(40);
        let f = |v: &Q| q(2) * v * (q(1) - v);
        let a = y - f(&u);
        let b = z - q(2) * f(&u);
        match k {
            0 => assert_eq!(u, c),
            1 => assert_eq!(a, q(36) * &c + f(&((b - f(&c)) / q(32)))),
            _ => assert_eq!(b, q(32) * &c + f(&((a - f(&c)) / q(36)))),
        }
    } else {
        let len = [42, 36, 30].map(q);
        let warp = [5, 4, 6].map(q);
        let a = (k + 1) % 3;
        let b = (k + 2) % 3;
        let det = &len[a] * &len[b] - &warp[a] * &warp[b] * &c * &c;
        let v = (&len[b] * &p[a] - &warp[a] * &c * &p[b]) / &det;
        let w = (&len[a] * &p[b] - &warp[b] * &c * &p[a]) / det;
        assert_eq!(p[k], &len[k] * c + &warp[k] * v * w);
    }
}

#[test]
fn all_six_surfaces_and_replay() {
    for s in [SADDLE, DOMES] {
        let b = stock(s);
        let a = rounded(&b, 0, [false; 2], 2);
        compare(&a, &rounded(&moved(&b), 0, [false; 2], 4));
        assert_eq!(a, stock(&a.to_json().to_string()));
        for g in &a.boundary_regions {
            if g.feature == "round/rolling_surface" {
                continue;
            }
            let src = b
                .boundary_regions
                .iter()
                .find(|f| f.lineage == g.lineage)
                .unwrap();
            let parent = a.parent(&g.region.parent_id).unwrap();
            for n in [1, 3] {
                let mut t = [
                    Ratio::new(n, 5).unwrap(),
                    Ratio::new(1 + n, 6).unwrap(),
                    Ratio::new(2, 7).unwrap(),
                ];
                t[g.region.axis] = r(g.region.upper as i128);
                on_face(
                    s == DOMES,
                    src.region.axis,
                    src.region.upper,
                    parent.evaluate(t).unwrap().point,
                );
            }
        }
    }
}

#[test]
fn refuse_a_reused_operation_and_an_oversized_setback() {
    let b = stock(SADDLE);
    let prior = b.to_json().to_string();
    for (op, radius) in [("feature-1", 2), ("new", 15)] {
        assert!(construct(&b, &b.parents[0].id, 0, [false; 2], r(radius), [2, 8], op).is_err())
    }
    assert_eq!(prior, b.to_json().to_string());
}
