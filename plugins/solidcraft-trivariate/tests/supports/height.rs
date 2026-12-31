//! Placement, records and singular-vertex metadata of a reviewed section.
use super::{Evidence, placed_candidate};
use serde_json::json;
use solidcraft_trivariate::{json::parse, nurbs_body::WideNurbsBody};
const CLOSE: &str =
    include_str!("../../../../benchmarks/fem-reference-parts/refused/lever_tangent_top.json");
const MOVED: &str = include_str!("../../../../tests/regressions/plane_partition/rod_tangent.json");

fn family(seed: u32, shift: usize) -> (String, [[i32; 3]; 2]) {
    let mut state = seed.wrapping_add(191732);
    let mut pick = |range: u32| {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        (state % range) as i32
    };
    let (a, b, t, h, r, s) = (
        55 + pick(11),
        101 + pick(13),
        11 + pick(3),
        33 + pick(7),
        16 + pick(4),
        8 + pick(3),
    );
    let (scale, x, y, z) = [(1, 0, 0, 0), (2, -19, 8, -2), (3, 21, -24, 7)][shift];
    let world = |mut p: [i32; 3]| {
        p.rotate_right(shift);
        p
    };
    let point = |u: i32, v: i32, w: i32| world([x + u * scale, y + v * scale, z + w * scale]);
    let mut history: serde_json::Value = serde_json::from_str(CLOSE).unwrap();
    let ops = history["script"]["commands"].as_array_mut().unwrap();
    let stock = &mut ops[0]["params"]["feature"];
    stock["corner"] = json!(point(0, 0, 0));
    for (key, n) in ["length", "width", "height"]
        .into_iter()
        .zip(world([a, b, t]))
    {
        stock[key] = json!((n * scale).to_string());
    }
    for (operation, (u, radius)) in ops.iter_mut().skip(1).zip([(0, r), (a, r), (0, s), (a, s)]) {
        let cylinder = &mut operation["params"]["feature"];
        cylinder["base"] = json!(point(u, b - r, 0));
        cylinder["axis"] = json!(world([0, 0, 1]));
        cylinder["radius"] = json!((radius * scale).to_string());
        cylinder["height"] = json!((h * scale).to_string());
    }
    (history.to_string(), [point(0, b, t), point(a, b, t)])
}

fn inspect(raw: &str, n: usize, axes: [&str; 3]) -> WideNurbsBody {
    let candidate = placed_candidate(raw, super::review_requested(&json!({})).unwrap())
        .unwrap_or_else(|e| panic!("{e}\n{raw}"));
    let v = &candidate.info;
    assert_eq!(v["construction"], "column_transition");
    assert_eq!(v["displaced_contacts"], n);
    assert_eq!(v["contact_bound_mm2"].is_null(), n == 0);
    assert_eq!(v["contact_axes"], json!(axes));
    assert_eq!(v["analysis_copy"], true);
    for flag in ["host_verified", "analysis_admitted", "cad_operand_updated"] {
        assert_eq!(v[flag], false);
    }
    let count = if n == 0 { 2 } else { 0 };
    assert_eq!(v["singular_span_vertices"].as_array().unwrap().len(), count);
    assert_eq!(
        v["map_regularity"],
        if count > 0 {
            "isolated_simple_vertices"
        } else {
            "strict"
        }
    );
    let Some(Evidence::Transition { changes, vertices }) = candidate.evidence.as_ref() else {
        panic!("missing height records")
    };
    assert_eq!(changes.lines().count(), n + 1);
    assert_eq!(vertices.matches("SimpleVertex {").count(), count);
    let body = WideNurbsBody::from_json(&parse(&candidate.net).unwrap()).unwrap();
    body.validate_interface_orientation().unwrap();
    let bundle = candidate.prepare(raw).unwrap();
    for (k, name) in [
        ("changes", "changes.tsv"),
        ("vertices", "vertices.txt"),
        ("body", "body.json"),
        ("step", "step"),
        ("timeline", "timeline.json"),
    ] {
        assert_eq!(bundle.reply[k], format!("transition.{name}"));
    }
    body
}

#[test]
#[ignore = "explicit transition review in release mode"]
fn restored_coordinates_keep_the_exact_endpoints() {
    for seed in 0..50 {
        for shift in 0..3 {
            let (raw, tips) = family(seed, shift);
            let mut axes = ["X", "Y", "Z"];
            axes.rotate_left(shift);
            let body = inspect(&raw, 0, axes);
            for tip in tips {
                assert!(
                    body.parents.iter().any(|parent| {
                        let [m, n, p] = parent.shape;
                        [0, m - 1].into_iter().any(|i| {
                            [0, n - 1].into_iter().any(|j| {
                                [0, p - 1].into_iter().any(|k| {
                                    let [x, y, z, w] = parent.controls[(i * n + j) * p + k];
                                    [x, y, z] == tip.map(|v| w * i128::from(v))
                                })
                            })
                        })
                    }),
                    "{tip:?}, {raw}"
                );
            }
        }
    }
}

#[test]
#[ignore = "explicit transition review in release mode"]
fn transition_evidence_stays_out_of_strict_exports() {
    for (source, count) in [(MOVED, 4), (CLOSE, 0)] {
        let error = placed_candidate(source, false).err().unwrap();
        inspect(source, count, ["X", "Y", "Z"]);
        assert_eq!(placed_candidate(source, false).err().unwrap(), error);
    }
    let invalid = CLOSE.replace("\"radius\": \"18\"", "\"radius\": \"0\"");
    assert_ne!(CLOSE, invalid);
    assert!(placed_candidate(&invalid, true).is_err());
}

#[test]
fn the_default_companion_describes_verified_tangent_rails() {
    for raw in [
        include_str!("../../../../tests/regressions/plane_partition/guided/rail_0.json"),
        include_str!("../../../../tests/regressions/plane_partition/guided/twins_17.json"),
        include_str!("../../../../tests/regressions/plane_partition/guided/biarc_17.json"),
    ] {
        let candidate =
            placed_candidate(raw, super::review_requested(&json!({})).unwrap()).unwrap();
        let v = &candidate.info;
        assert_eq!(v["map_regularity"], "simple_contact_rails");
        assert!(v["singular_span_vertices"].as_array().unwrap().is_empty());
        assert!(!v["singular_span_rails"].as_array().unwrap().is_empty());
        let pairs = v["sketch_contacts"].as_array().unwrap();
        assert!(
            !pairs.is_empty()
                && pairs
                    .iter()
                    .all(|c| c["closing"] == true && c["exact"] == true)
        );
        assert_eq!(v["displaced_contacts"], 0);
        assert_eq!(v["analysis_admitted"], false);
        let Some(Evidence::Transition { vertices, .. }) = candidate.evidence.as_ref() else {
            panic!("missing singular segment")
        };
        assert!(vertices.contains("SimpleRail {"));
    }
}
