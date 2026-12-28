//! Intersections with the original end surfaces, including contact
//! stations beyond the source interval.
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::rolling::whole::{fit, Path},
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
#[test]
fn generated() {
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
        let a = path(&b, n % 3, ends, 1);
        let m = path(&moved(&b), n % 3, ends, 2);
        assert!(a.patches().eq(m.patches()));
    }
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
