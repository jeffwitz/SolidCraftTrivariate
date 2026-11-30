// Rational NURBS loops in `sketch_layers_v2` Boolean recipes.
//
// The volume oracle integrates the stored rational trivariate maps by
// Gauss-Legendre quadrature (independent of the planner) and compares it
// with the analytic section areas implied by the recipe parameters.

use solidcraft_trivariate::{interchange, json, json::Json};

/// Homogeneous quarter circle `(1-t^2, 2t)/(1+t^2)` rotated by `k` quarter turns.
fn quarter(k: usize) -> [(i64, i64, i64); 3] {
    let mut q = [(1, 0, 1), (1, 1, 1), (0, 2, 2)];
    for _ in 0..k {
        for c in &mut q {
            *c = (-c.1, c.0, c.2);
        }
    }
    q
}

#[derive(Clone, Copy)]
struct Placement {
    /// Rational rotation `(a, b, c)` with `a^2 + b^2 = c^2`.
    rotation: (i64, i64, i64),
    translation: (i64, i64),
    scale: i64,
}

const IDENTITY: Placement = Placement {
    rotation: (1, 0, 1),
    translation: (0, 0),
    scale: 1,
};

impl Placement {
    /// Similarity: rotation `(a, b)` scaled by `c` times `scale`, then an
    /// integer translation. Integer vertices stay integer.
    fn apply(&self, (x, y, w): (i64, i64, i64)) -> (i64, i64, i64) {
        let (a, b, _) = self.rotation;
        let (x, y) = (a * x - b * y, b * x + a * y);
        (
            self.scale * x + self.translation.0 * w,
            self.scale * y + self.translation.1 * w,
            w,
        )
    }
    fn point(&self, x: i64, y: i64) -> (i64, i64, i64) {
        self.apply((x, y, 1))
    }
    fn factor(&self) -> i64 {
        self.rotation.2 * self.scale
    }
}

fn entity(id: &str, degree: usize, controls: &[(i64, i64, i64)]) -> String {
    let knots: Vec<i64> = std::iter::repeat(0)
        .take(degree + 1)
        .chain(std::iter::repeat(1).take(degree + 1))
        .collect();
    let c: Vec<String> = controls
        .iter()
        .map(|(x, y, w)| format!("[{x},{y},{w}]"))
        .collect();
    format!(
        r#"{{"id":"{id}","degree":{degree},"knots":{knots:?},"controls":[{}]}}"#,
        c.join(",")
    )
}

/// Full circle as one degree-2 NURBS with nonuniform knots.
fn circle(id: &str, cx: i64, cy: i64, r: i64, at: Placement) -> String {
    let base = [
        (1, 0, 1),
        (1, 1, 1),
        (0, 2, 2),
        (-2, 2, 2),
        (-4, 0, 4),
        (-4, -4, 4),
        (0, -8, 8),
        (8, -8, 8),
        (16, 0, 16),
    ];
    let c: Vec<String> = base
        .iter()
        .map(|&(x, y, w)| at.apply((w * cx + r * x, w * cy + r * y, w)))
        .map(|(x, y, w)| format!("[{x},{y},{w}]"))
        .collect();
    format!(
        r#"{{"id":"{id}","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{}]}}"#,
        c.join(",")
    )
}

/// Counterclockwise rounded rectangle: four line and four arc entities.
fn rounded(prefix: &str, x0: i64, y0: i64, x1: i64, y1: i64, r: i64, at: Placement) -> Vec<String> {
    let arc = |k: usize, cx: i64, cy: i64| -> Vec<(i64, i64, i64)> {
        quarter(k)
            .iter()
            .map(|&(x, y, w)| at.apply((w * cx + r * x, w * cy + r * y, w)))
            .collect()
    };
    vec![
        entity(
            &format!("{prefix}-bottom"),
            1,
            &[at.point(x0 + r, y0), at.point(x1 - r, y0)],
        ),
        entity(&format!("{prefix}-c1"), 2, &arc(3, x1 - r, y0 + r)),
        entity(
            &format!("{prefix}-right"),
            1,
            &[at.point(x1, y0 + r), at.point(x1, y1 - r)],
        ),
        entity(&format!("{prefix}-c2"), 2, &arc(0, x1 - r, y1 - r)),
        entity(
            &format!("{prefix}-top"),
            1,
            &[at.point(x1 - r, y1), at.point(x0 + r, y1)],
        ),
        entity(&format!("{prefix}-c3"), 2, &arc(1, x0 + r, y1 - r)),
        entity(
            &format!("{prefix}-left"),
            1,
            &[at.point(x0, y1 - r), at.point(x0, y0 + r)],
        ),
        entity(&format!("{prefix}-c4"), 2, &arc(2, x0 + r, y0 + r)),
    ]
}

fn operation(id: &str, add: bool, z: (i64, i64), entities: &[String]) -> String {
    format!(
        r#"{{"id":"{id}","operation_id":"op-{id}","operation":"{}","z_interval_mm":[{},{}],"nurbs_entities":[{}]}}"#,
        if add { "add" } else { "remove" },
        z.0,
        z.1,
        entities.join(",")
    )
}

fn polygon_operation(
    id: &str,
    add: bool,
    z: (i64, i64),
    vertices: &[(i64, i64)],
    at: Placement,
) -> String {
    let v: Vec<String> = vertices
        .iter()
        .map(|&(x, y)| {
            let (x, y, _) = at.point(x, y);
            format!("[{x},{y}]")
        })
        .collect();
    let ids: Vec<String> = (0..vertices.len())
        .map(|i| format!("\"{id}-e{i}\""))
        .collect();
    format!(
        r#"{{"id":"{id}","operation_id":"op-{id}","operation":"{}","z_interval_mm":[{},{}],"vertices":[{}],"entity_ids":[{}]}}"#,
        if add { "add" } else { "remove" },
        z.0,
        z.1,
        v.join(","),
        ids.join(",")
    )
}

fn recipe(outer: &[String], operations: &[String], height: i64) -> Json {
    json::parse(&format!(
        r#"{{"family":"sketch_layers_v2","base_operation_id":"body",
        "outer":{{"id":"outer","nurbs_entities":[{}]}},
        "operations":[{}],"height_mm":{height}}}"#,
        outer.join(","),
        operations.join(",")
    ))
    .unwrap()
}

fn gauss(n: usize) -> Vec<(f64, f64)> {
    // Golub-Welsch free: Newton iteration on Legendre roots, mapped to [0,1].
    let mut out = Vec::new();
    for i in 0..n {
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        out.push(((1.0 - x) / 2.0, 1.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

fn basis(p: usize, t: f64) -> (Vec<f64>, Vec<f64>) {
    let binom = |n: usize, k: usize| (0..k).fold(1.0, |a, i| a * (n - i) as f64 / (i + 1) as f64);
    let b = |n: usize, i: usize| binom(n, i) * t.powi(i as i32) * (1.0 - t).powi((n - i) as i32);
    let value = (0..=p).map(|i| b(p, i)).collect();
    let derivative = (0..=p)
        .map(|i| {
            let left = if i > 0 { b(p - 1, i - 1) } else { 0.0 };
            let right = if i < p { b(p - 1, i) } else { 0.0 };
            p as f64 * (left - right)
        })
        .collect();
    (value, derivative)
}

fn blocks(model: &Json) -> Vec<([usize; 3], Vec<[f64; 4]>)> {
    model
        .field("blocks")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|b| {
            let d: Vec<usize> = b
                .field("degrees")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(|v| v.number().unwrap())
                .collect();
            let c = b
                .field("controls")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(|p| {
                    let v: Vec<f64> = p
                        .items()
                        .unwrap()
                        .iter()
                        .map(|x| x.number::<i64>().unwrap() as f64)
                        .collect();
                    [v[0], v[1], v[2], v[3]]
                })
                .collect();
            ([d[0], d[1], d[2]], c)
        })
        .collect()
}

/// Volume and minimum sampled Jacobian of all stored blocks.
fn volume(model: &Json) -> (f64, f64) {
    let rule = gauss(24);
    let mut total = 0.0;
    let mut minimum = f64::INFINITY;
    for (d, controls) in blocks(model) {
        let scale = controls.iter().map(|c| c[3]).fold(0.0, f64::max);
        for &(u, wu) in &rule {
            for &(v, wv) in &rule {
                for &(w, ww) in &rule {
                    let (bu, du) = basis(d[0], u);
                    let (bv, dv) = basis(d[1], v);
                    let (bw, dw) = basis(d[2], w);
                    let mut h = [0.0; 4];
                    let mut g = [[0.0; 4]; 3];
                    for i in 0..=d[0] {
                        for j in 0..=d[1] {
                            for k in 0..=d[2] {
                                let c = controls[(i * (d[1] + 1) + j) * (d[2] + 1) + k];
                                let weights = [
                                    bu[i] * bv[j] * bw[k],
                                    du[i] * bv[j] * bw[k],
                                    bu[i] * dv[j] * bw[k],
                                    bu[i] * bv[j] * dw[k],
                                ];
                                for m in 0..4 {
                                    h[m] += weights[0] * c[m] / scale;
                                    for a in 0..3 {
                                        g[a][m] += weights[a + 1] * c[m] / scale;
                                    }
                                }
                            }
                        }
                    }
                    let mut jac = [[0.0; 3]; 3];
                    for a in 0..3 {
                        for m in 0..3 {
                            jac[m][a] = (g[a][m] * h[3] - h[m] * g[a][3]) / (h[3] * h[3]);
                        }
                    }
                    let det = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1])
                        - jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0])
                        + jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
                    minimum = minimum.min(det);
                    total += wu * wv * ww * det;
                }
            }
        }
    }
    (total, minimum)
}

fn build(recipe: &Json) -> Result<Json, String> {
    interchange::build(recipe).map_err(|e| e.to_string())
}

fn rounded_area(w: i64, h: i64, r: i64) -> f64 {
    (w * h) as f64 - (4.0 - std::f64::consts::PI) * (r * r) as f64
}

fn circle_area(r: i64) -> f64 {
    std::f64::consts::PI * (r * r) as f64
}

fn lineage_entities(model: &Json, role: &str) -> std::collections::BTreeSet<String> {
    model
        .field("design_faces")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .filter_map(|f| {
            let l = f.field("lineage").ok()?;
            (l.field("role").ok()?.text().ok()? == role)
                .then(|| {
                    l.field("sketch_entity_id")
                        .ok()?
                        .text()
                        .ok()
                        .map(str::to_owned)
                })
                .flatten()
        })
        .collect()
}

#[test]
fn rounded_plate_with_curved_bores_slot_and_polygonal_blind_pocket() {
    let outer = rounded("plate", 0, 0, 60, 40, 6, IDENTITY);
    let ops = [
        operation(
            "bore",
            false,
            (0, 12),
            &[circle("bore-circle", 15, 20, 5, IDENTITY)],
        ),
        operation(
            "slot",
            false,
            (0, 12),
            &rounded("slot", 30, 26, 52, 34, 3, IDENTITY),
        ),
        polygon_operation(
            "pocket",
            false,
            (7, 12),
            &[(30, 6), (52, 6), (52, 20), (30, 20)],
            IDENTITY,
        ),
    ];
    let r = recipe(&outer, &ops, 12);
    let model = build(&r).unwrap();
    let report = interchange::audit(&model).unwrap();
    assert_eq!(report.field("status").unwrap().text().unwrap(), "valid");
    let expected = rounded_area(60, 40, 6) * 12.0
        - circle_area(5) * 12.0
        - rounded_area(22, 8, 3) * 12.0
        - (22.0 * 14.0) * 5.0;
    let (v, min_det) = volume(&model);
    assert!(min_det > 0.0, "sampled Jacobian {min_det}");
    assert!(
        (v - expected).abs() < 1e-9 * expected,
        "volume {v} expected {expected}"
    );
    let walls = lineage_entities(&model, "through_wall");
    assert!(
        walls.contains("bore-circle") && walls.contains("slot-c2"),
        "{walls:?}"
    );
    let pocket = lineage_entities(&model, "pocket_wall");
    assert!(
        pocket.contains("pocket-e0") && pocket.contains("pocket-e3"),
        "{pocket:?}"
    );
    let lateral = lineage_entities(&model, "lateral");
    assert!(
        lateral.contains("plate-c3") && lateral.contains("plate-left"),
        "{lateral:?}"
    );
}

#[test]
fn concave_curved_outline_with_a_bore() {
    // L-shaped outline: the reentrant corner is a concave quarter arc.
    let q = |k: usize, cx: i64, cy: i64, r: i64| -> Vec<(i64, i64, i64)> {
        quarter(k)
            .iter()
            .map(|&(x, y, w)| (w * cx + r * x, w * cy + r * y, w))
            .collect()
    };
    let reverse = |mut v: Vec<(i64, i64, i64)>| {
        v.reverse();
        v
    };
    let outer = vec![
        entity("bottom", 1, &[(0, 0, 1), (40, 0, 1)]),
        entity("right", 1, &[(40, 0, 1), (40, 14, 1)]),
        entity("step", 1, &[(40, 14, 1), (24, 14, 1)]),
        entity("inner-arc", 2, &reverse(q(2, 24, 20, 6))),
        entity("riser", 1, &[(18, 20, 1), (18, 40, 1)]),
        entity("top", 1, &[(18, 40, 1), (0, 40, 1)]),
        entity("left", 1, &[(0, 40, 1), (0, 0, 1)]),
    ];
    let ops = [operation(
        "bore",
        false,
        (0, 6),
        &[circle("bore", 9, 9, 4, IDENTITY)],
    )];
    let model = build(&recipe(&outer, &ops, 6)).unwrap();
    assert!(interchange::audit(&model).is_ok());
    let area = 40.0 * 14.0 + 18.0 * 26.0 + (36.0 - std::f64::consts::PI * 9.0) - circle_area(4);
    let (v, min_det) = volume(&model);
    assert!(min_det > 0.0);
    assert!(
        (v - area * 6.0).abs() < 1e-9 * area * 6.0,
        "volume {v} expected {}",
        area * 6.0
    );
}

#[test]
fn invariant_under_rotation_translation_and_scaling() {
    let placements = [
        IDENTITY,
        Placement {
            rotation: (3, 4, 5),
            translation: (0, 0),
            scale: 1,
        },
        Placement {
            rotation: (0, 1, 1),
            translation: (-7, 11),
            scale: 1,
        },
        Placement {
            rotation: (1, 0, 1),
            translation: (3, -2),
            scale: 2,
        },
        Placement {
            rotation: (-5, 12, 13),
            translation: (5, 5),
            scale: 1,
        },
    ];
    for at in placements {
        let f = at.factor();
        let outer = rounded("plate", 0, 0, 40, 30, 5, at);
        let ops = [
            operation("bore", false, (0, 8 * f), &[circle("bore", 12, 15, 6, at)]),
            polygon_operation(
                "pocket",
                false,
                (3 * f, 8 * f),
                &[(24, 8), (34, 8), (34, 22), (24, 22)],
                at,
            ),
        ];
        let model = build(&recipe(&outer, &ops, 8 * f)).unwrap();
        assert!(interchange::audit(&model).is_ok());
        let s = f as f64;
        let expected = ((rounded_area(40, 30, 5) - circle_area(6)) * 8.0 - 140.0 * 5.0) * s * s * s;
        let (v, min_det) = volume(&model);
        assert!(min_det > 0.0);
        assert!(
            (v - expected).abs() < 1e-9 * expected,
            "placement volume {v} expected {expected}"
        );
    }
}

/// Seeded corpus: rounded plates with up to three disjoint features: curved
/// through bores and slots, polygonal through holes and blind pockets, in
/// random rotations, translations and scales.
#[test]
fn seeded_corpus_of_curved_boolean_sketches_builds_and_matches_volumes() {
    let mut state: u64 = 0x5eed_2026_1129;
    let mut next = |m: i64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 33) % m as u64) as i64
    };
    let rotations = [
        (1, 0, 1),
        (3, 4, 5),
        (4, 3, 5),
        (0, 1, 1),
        (-5, 12, 13),
        (8, 15, 17),
    ];
    let mut built = 0;
    for case in 0..60 {
        let at = Placement {
            rotation: rotations[next(rotations.len() as i64) as usize],
            translation: (next(21) - 10, next(21) - 10),
            scale: 1,
        };
        let f = at.factor();
        let r_outer = 2 + next(6);
        let height = 6 + next(10);
        let outer = rounded("plate", 0, 0, 72, 48, r_outer, at);
        let mut expected = rounded_area(72, 48, r_outer) * height as f64;
        let mut ops = Vec::new();
        for slot in 0..1 + next(3) {
            let (cx, cy) = (12 + 24 * slot, 14 + next(20));
            match next(4) {
                0 => {
                    let r = 3 + next(5);
                    ops.push(operation(
                        &format!("f{slot}"),
                        false,
                        (0, height * f),
                        &[circle(&format!("c{slot}"), cx, cy, r, at)],
                    ));
                    expected -= circle_area(r) * height as f64;
                }
                1 => {
                    let (hw, hh, r) = (5 + next(4), 5 + next(4), 1 + next(3));
                    let loop_ = rounded(
                        &format!("p{slot}"),
                        cx - hw,
                        cy - hh,
                        cx + hw,
                        cy + hh,
                        r,
                        at,
                    );
                    ops.push(operation(
                        &format!("f{slot}"),
                        false,
                        (0, height * f),
                        &loop_,
                    ));
                    expected -= rounded_area(2 * hw, 2 * hh, r) * height as f64;
                }
                kind => {
                    let (hw, hh) = (4 + next(5), 4 + next(5));
                    let z0 = if kind == 2 { 0 } else { 1 + next(height - 1) };
                    let square = [
                        (cx - hw, cy - hh),
                        (cx + hw, cy - hh),
                        (cx + hw, cy + hh),
                        (cx - hw, cy + hh),
                    ];
                    ops.push(polygon_operation(
                        &format!("f{slot}"),
                        false,
                        (z0 * f, height * f),
                        &square,
                        at,
                    ));
                    expected -= (4 * hw * hh) as f64 * (height - z0) as f64;
                }
            }
        }
        let model =
            build(&recipe(&outer, &ops, height * f)).unwrap_or_else(|e| panic!("case {case}: {e}"));
        assert!(interchange::audit(&model).is_ok(), "case {case}");
        let s = f as f64;
        let (v, min_det) = volume(&model);
        assert!(min_det > 0.0, "case {case}");
        let expected = expected * s * s * s;
        assert!(
            (v - expected).abs() < 1e-9 * expected,
            "case {case}: volume {v} expected {expected}"
        );
        built += 1;
    }
    assert!(built >= 50);
}

#[test]
fn near_miss_sketches_are_refused() {
    let outer = rounded("plate", 0, 0, 40, 30, 5, IDENTITY);
    // Bore crossing the plate boundary.
    let crossing = [operation(
        "bore",
        false,
        (0, 8),
        &[circle("bore", 4, 15, 6, IDENTITY)],
    )];
    assert!(build(&recipe(&outer, &crossing, 8)).is_err());
    // Two intersecting bores.
    let overlap = [
        operation("a", false, (0, 8), &[circle("a", 15, 15, 5, IDENTITY)]),
        operation("b", false, (0, 8), &[circle("b", 22, 15, 5, IDENTITY)]),
    ];
    assert!(build(&recipe(&outer, &overlap, 8)).is_err());
    // Interval above the stock.
    let high = [operation(
        "bore",
        false,
        (0, 9),
        &[circle("bore", 20, 15, 5, IDENTITY)],
    )];
    assert_eq!(
        build(&recipe(&outer, &high, 8)).unwrap_err(),
        "invalid_sketch_cut_interval"
    );
    // Curved blind pocket: material on both sides of the curve.
    let blind = [operation(
        "pocket",
        false,
        (3, 8),
        &[circle("pocket", 20, 15, 5, IDENTITY)],
    )];
    assert_eq!(
        build(&recipe(&outer, &blind, 8)).unwrap_err(),
        "curved_skeleton_two_sided_curved_loop_unsupported"
    );
    // Open loop: the last entity does not return to the first.
    let mut open = rounded("plate", 0, 0, 40, 30, 5, IDENTITY);
    open[6] = entity("plate-left", 1, &[(0, 25, 1), (0, 6, 1)]);
    let ops = [operation(
        "bore",
        false,
        (0, 8),
        &[circle("bore", 20, 15, 5, IDENTITY)],
    )];
    assert_eq!(
        build(&recipe(&open, &ops, 8)).unwrap_err(),
        "curved_sketch_entities_must_form_one_closed_loop"
    );
}

#[test]
fn tampered_models_fail_replay_audit() {
    let outer = rounded("plate", 0, 0, 40, 30, 5, IDENTITY);
    let ops = [operation(
        "bore",
        false,
        (0, 8),
        &[circle("bore", 20, 15, 5, IDENTITY)],
    )];
    let model = build(&recipe(&outer, &ops, 8)).unwrap();
    let text = model.to_string();
    let tampered = json::parse(&text.replacen("\"controls\":[[", "\"controls\":[[1", 1)).unwrap();
    assert!(interchange::audit(&tampered).is_err());
}

#[test]
fn curved_models_reach_semantic_edge_preflight() {
    use solidcraft_trivariate::edge_ops::{request::classify_model, EdgeClass};
    let outer = rounded("plate", 0, 0, 60, 40, 6, IDENTITY);
    let ops = [
        operation(
            "bore",
            false,
            (0, 12),
            &[circle("bore-circle", 15, 20, 5, IDENTITY)],
        ),
        polygon_operation(
            "pocket",
            false,
            (7, 12),
            &[(30, 6), (52, 6), (52, 20), (30, 20)],
            IDENTITY,
        ),
    ];
    let model = build(&recipe(&outer, &ops, 12)).unwrap();
    let chains = classify_model(&model).unwrap_or_else(|e| panic!("{e:?}"));
    let names = |c: &solidcraft_trivariate::edge_ops::request::ClassifiedChain| {
        c.adjacent_design_faces.join(" | ")
    };
    // Both rims of the curved bore are cap-to-wall chains.
    let bore_rims: Vec<_> = chains
        .iter()
        .filter(|c| names(c).contains("bore-circle"))
        .collect();
    assert_eq!(
        bore_rims.len(),
        2,
        "{:?}",
        chains.iter().map(names).collect::<Vec<_>>()
    );
    assert!(bore_rims.iter().all(|c| matches!(c.class, EdgeClass::C)));
    // The polygonal pocket keeps its floor-to-wall chains.
    assert!(chains.iter().any(|c| matches!(c.class, EdgeClass::F)));
}
