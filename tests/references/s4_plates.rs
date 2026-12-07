//! Shared fixtures of the S4 tests: plates with a spline hole and a square
//! hole, wall lookup, an independent quadrature volume.

#![allow(dead_code)]

use solidcraft_trivariate::json::Json;
use solidcraft_trivariate::nurbs_body::NurbsBody;
use solidcraft_trivariate::section_patches;

/// Plate `50 x 20 x 8` scaled by `k` with a convex cubic spline hole and a
/// square hole (two independent contours).
pub fn spline_and_square_plate(k: f64) -> Json {
    spline_and_square_plate_posed(k, 0, [0.0, 0.0])
}

/// The plate turned by `quarter` quarter turns about the origin, then
/// translated by `t` (rigid motion of the sketch plane) and scaled by `k`.
pub fn spline_and_square_plate_posed(k: f64, quarter: usize, t: [f64; 2]) -> Json {
    let (a, b) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][quarter % 4];
    let h = |q: [f64; 2]| {
        [
            k * (a * q[0] - b * q[1] + t[0]),
            k * (b * q[0] + a * q[1] + t[1]),
            1.0,
        ]
    };
    let polygon = |v: &[[f64; 2]]| -> Vec<Vec<[f64; 3]>> {
        (0..v.len())
            .map(|i| vec![h(v[i]), h(v[(i + 1) % v.len()])])
            .collect()
    };
    let mut spans = polygon(&[[0.0, 0.0], [50.0, 0.0], [50.0, 20.0], [0.0, 20.0]]);
    let mut ids: Vec<String> = ["l1", "l2", "l3", "l4"].map(String::from).to_vec();
    let p = [[15.0, 16.0], [9.803847577, 7.0], [20.196152423, 7.0]];
    let t = [[-13.856, 0.0], [6.928, -12.0], [6.928, 12.0]];
    for i in 0..3 {
        let (x, y) = (p[i], p[(i + 1) % 3]);
        let (tx, ty) = (t[i], t[(i + 1) % 3]);
        spans.push(
            [
                x,
                [x[0] + tx[0] / 3.0, x[1] + tx[1] / 3.0],
                [y[0] - ty[0] / 3.0, y[1] - ty[1] / 3.0],
                y,
            ]
            .map(h)
            .to_vec(),
        );
        ids.push("s".into());
    }
    let square = polygon(&[[35.0, 6.0], [43.0, 6.0], [43.0, 14.0], [35.0, 14.0]]);
    ids.extend(["q1", "q2", "q3", "q4"].map(String::from));
    spans.extend(square);
    section_patches::section_recipe_from_spans(&spans, &ids, 8.0 * k, "sk").unwrap()
}

pub fn wall_feature(body: &NurbsBody, operation: &str) -> (String, Vec<String>) {
    let walls: Vec<_> = body
        .boundary_regions
        .iter()
        .filter(|r| r.lineage.field("operation_id").and_then(|v| v.text()).ok() == Some(operation))
        .collect();
    let mut parents: Vec<String> = walls.iter().map(|r| r.region.parent_id.clone()).collect();
    parents.sort();
    parents.dedup();
    (walls[0].feature.clone(), parents)
}

/// Volume by Gauss quadrature of the Jacobian (independent of the kernel's
/// volume code).
pub fn body_volume(body: &NurbsBody) -> f64 {
    let gauss = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let bern = |n: usize, i: usize, t: f64| {
        let mut c = 1.0;
        for k in 0..i {
            c = c * (n - k) as f64 / (k + 1) as f64;
        }
        c * t.powi(i as i32) * (1.0 - t).powi((n - i) as i32)
    };
    let mut total = 0.0;
    for parent in &body.parents {
        for cell in parent.extract_bezier().unwrap() {
            let [p, q, r] = cell.block.degrees;
            let c = &cell.block.controls;
            let eval = |u: f64, v: f64, w: f64| {
                let mut h = [0.0; 4];
                for i in 0..=p {
                    for j in 0..=q {
                        for k in 0..=r {
                            let b = bern(p, i, u) * bern(q, j, v) * bern(r, k, w);
                            let x = c[(i * (q + 1) + j) * (r + 1) + k];
                            for m in 0..4 {
                                h[m] += b * x[m] as f64;
                            }
                        }
                    }
                }
                [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
            };
            let e = 1e-7;
            let (su, sv, sw) = (2usize, 2usize, 8usize);
            for (gu0, wu) in (0..su).flat_map(|k| {
                gauss
                    .iter()
                    .map(move |&(g, w)| ((k as f64 + (g + 1.0) / 2.0) / su as f64, w / su as f64))
            }) {
                for (gv0, wv) in (0..sv).flat_map(|k| {
                    gauss.iter().map(move |&(g, w)| {
                        ((k as f64 + (g + 1.0) / 2.0) / sv as f64, w / sv as f64)
                    })
                }) {
                    for (gw0, ww) in (0..sw).flat_map(|k| {
                        gauss.iter().map(move |&(g, w)| {
                            ((k as f64 + (g + 1.0) / 2.0) / sw as f64, w / sw as f64)
                        })
                    }) {
                        let (u, v, w) = (gu0, gv0, gw0);
                        let d = |a: [f64; 3], b: [f64; 3]| {
                            [
                                (a[0] - b[0]) / (2.0 * e),
                                (a[1] - b[1]) / (2.0 * e),
                                (a[2] - b[2]) / (2.0 * e),
                            ]
                        };
                        let du = d(eval(u + e, v, w), eval(u - e, v, w));
                        let dv = d(eval(u, v + e, w), eval(u, v - e, w));
                        let dw = d(eval(u, v, w + e), eval(u, v, w - e));
                        let det = du[0] * (dv[1] * dw[2] - dv[2] * dw[1])
                            - du[1] * (dv[0] * dw[2] - dv[2] * dw[0])
                            + du[2] * (dv[0] * dw[1] - dv[1] * dw[0]);
                        total += det * wu * wv * ww / 8.0;
                    }
                }
            }
        }
    }
    total
}
