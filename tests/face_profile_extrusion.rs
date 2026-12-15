//! Straight-tool volumes and curved wall controls provide independent checks
//! of material selection, embedding and boundary export.
use solidcraft_trivariate::{
    face_profile_extrusion::{build, FaceProfileExtrusion},
    interchange, step_boundary,
};

fn rectangle(operation: &str) -> FaceProfileExtrusion {
    let corners = [[3., 2., 1.], [7., 2., 1.], [7., 6., 1.], [3., 6., 1.]];
    FaceProfileExtrusion {
        spans: (0..4)
            .map(|i| vec![corners[i], corners[(i + 1) % 4]])
            .collect(),
        bounds: [[0., 10.], [0., 8.]],
        thickness: 6.,
        depth: 2.,
        operation: operation.into(),
        frame: [[0., 0., 6.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        tolerance: 1e-6,
    }
}

#[test]
fn complete_box_and_tool_have_closed_exportable_shells() {
    for operation in ["tool", "cut", "add"] {
        let recipe = rectangle(operation);
        let model = build(&recipe).unwrap_or_else(|e| panic!("{operation}: {e}"));
        assert_eq!(
            interchange::audit(&model)
                .unwrap()
                .field("status")
                .unwrap()
                .text(),
            Ok("valid")
        );
        let step =
            step_boundary::export_step(&model).unwrap_or_else(|e| panic!("{operation}: {e}"));
        assert_eq!(step.matches("MANIFOLD_SOLID_BREP(").count(), 1);
    }
}
#[test]
fn open_profile_is_not_admitted() {
    let mut recipe = rectangle("cut");
    recipe.spans.pop();
    assert!(build(&recipe).is_err());
}

#[test]
fn quintic_profile_preserves_degree_in_the_exported_boundary() {
    let mut r = rectangle("tool");
    r.spans[0] = vec![
        [3., 2., 1.],
        [3.5, 1.9, 1.],
        [4.5, 1.7, 1.],
        [5.5, 1.65, 1.],
        [6.5, 1.95, 1.],
        [7., 2., 1.],
    ];
    let model = build(&r).unwrap();
    let step = step_boundary::export_step(&model).unwrap();
    assert!(step.contains("B_SPLINE_CURVE(5,"));
    assert!(step.contains("B_SPLINE_SURFACE(5,1,") || step.contains("B_SPLINE_SURFACE(1,5,"));
}

#[test]
fn rational_profile_span_identity_reaches_reconstructed_design_faces() {
    for seed in 0..50 {
        for variant in 0..3 {
            let input = rational_circle_recipe(seed, variant);
            let model = interchange::build(&input).unwrap();
            assert_eq!(
                interchange::audit(&model)
                    .unwrap()
                    .field("status")
                    .unwrap()
                    .text(),
                Ok("valid")
            );
            let observed = model
                .field("design_faces")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .filter_map(|face| {
                    face.field("lineage")
                        .unwrap()
                        .field("sketch_entity_id")
                        .ok()
                })
                .map(|id| id.text().unwrap().to_owned())
                .collect::<std::collections::BTreeSet<_>>();
            let expected = (0..4)
                .map(|i| format!("arc-{seed}-{i}"))
                .collect::<std::collections::BTreeSet<_>>();
            assert_eq!(observed, expected, "seed={seed} variant={variant}");
        }
    }
}

fn rational_circle_recipe(seed: i32, variant: usize) -> solidcraft_trivariate::json::Json {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let radius = (1 + seed % 7) as f64;
    let scale = if variant == 0 { 1.0 } else { 1.5 };
    let translation = match variant {
        0 => [0., 0.],
        1 => [12., -7.],
        _ => [-9., 14.],
    };
    let base = [
        vec![
            [radius, 0., 1.],
            [radius * w, radius * w, w],
            [0., radius, 1.],
        ],
        vec![
            [0., radius, 1.],
            [-radius * w, radius * w, w],
            [-radius, 0., 1.],
        ],
        vec![
            [-radius, 0., 1.],
            [-radius * w, -radius * w, w],
            [0., -radius, 1.],
        ],
        vec![
            [0., -radius, 1.],
            [radius * w, -radius * w, w],
            [radius, 0., 1.],
        ],
    ];
    let spans = base
        .iter()
        .map(|span| {
            span.iter()
                .map(|[x, y, weight]| {
                    let [x, y] = if variant == 0 { [*x, *y] } else { [-*y, *x] };
                    [
                        x * scale + translation[0] * weight,
                        y * scale + translation[1] * weight,
                        *weight,
                    ]
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let controls = spans
        .iter()
        .map(|span| {
            format!(
                "[{}]",
                span.iter()
                    .map(|p| format!("[{},{},{}]", p[0], p[1], p[2]))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let reach = radius * scale + 2.0;
    let [[xmin, xmax], [ymin, ymax]] = [
        [translation[0] - reach, translation[0] + reach],
        [translation[1] - reach, translation[1] + reach],
    ];
    let ids = (0..4)
        .map(|i| format!("\"arc-{seed}-{i}\""))
        .collect::<Vec<_>>()
        .join(",");
    solidcraft_trivariate::json::parse(&format!(
        "{{\"family\":\"face_profile_extrusion_v1\",\"operation\":\"tool\",\
        \"bounds_mm\":[[{xmin},{xmax}],[{ymin},{ymax}]],\"thickness_mm\":4,\"depth_mm\":2,\
        \"tolerance_mm\":0.000001,\"frame\":[[0,0,4],[1,0,0],[0,1,0],[0,0,1]],\
        \"spans\":[{controls}],\"operation_id\":\"profile-{seed}\",\"entity_ids\":[{ids}]}}"
    ))
    .unwrap()
}

#[test]
fn lineaged_profile_stock_cuts_refuse_until_parent_provenance_is_available() {
    let mut input = rational_circle_recipe(2, 0);
    let solidcraft_trivariate::json::Json::Object(fields) = &mut input else {
        unreachable!();
    };
    fields.insert(
        "operation".into(),
        solidcraft_trivariate::json::Json::String("cut".into()),
    );
    assert_eq!(interchange::build(&input), Err("LineageUnavailable"));
}

#[test]
fn consecutive_bezier_spans_keep_their_shared_entity_identity() {
    let mut input = rational_circle_recipe(8, 1);
    let solidcraft_trivariate::json::Json::Object(fields) = &mut input else {
        unreachable!();
    };
    fields.insert(
        "entity_ids".into(),
        solidcraft_trivariate::json::Json::Array(
            (0..4)
                .map(|_| solidcraft_trivariate::json::Json::String("one-circle".into()))
                .collect(),
        ),
    );
    let model = interchange::build(&input).unwrap();
    assert_eq!(
        interchange::audit(&model)
            .unwrap()
            .field("status")
            .unwrap()
            .text(),
        Ok("valid")
    );
    let walls = model
        .field("design_faces")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .filter_map(|face| {
            face.field("lineage")
                .unwrap()
                .field("sketch_entity_id")
                .ok()
        })
        .map(|id| id.text().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(walls.len(), 8);
    assert!(walls.iter().all(|id| *id == "one-circle"));
}

#[test]
fn legacy_profile_without_lineage_keeps_its_unchanged_design_face_records() {
    let model = build(&rectangle("tool")).unwrap();
    for face in model.field("design_faces").unwrap().items().unwrap() {
        assert!(face.field("lineage").is_err());
    }
}

#[test]
fn spline_control_outside_support_has_a_certified_blind_pocket_and_floor() {
    let spans = vec![
        vec![
            [3.2, 8., 1.],
            [22.537987137167203, 9.119655797428527, 1.],
            [41.87597427433441, 10.239311594857053, 1.],
            [38.6, 8., 1.],
        ],
        vec![
            [38.6, 8., 1.],
            [36.4511200071422, 6.531120368782357, 1.],
            [24.572079465685913, 3.616970207129347, 1.],
            [15.8, 3.6, 1.],
        ],
        vec![
            [15.8, 3.6, 1.],
            [11.151738492987592, 3.5910076098975234, 1.],
            [7.375869246493796, 4.395503804948762, 1.],
            [3.6, 5.199999999999999, 1.],
        ],
        vec![[3.6, 5.199999999999999, 1.], [3.2, 8., 1.]],
    ];
    let mut recipe = rectangle("cut");
    recipe.spans = spans;
    recipe.bounds = [[0., 40.], [0., 12.]];
    recipe.depth = 1.;
    let model = build(&recipe).unwrap();
    assert_eq!(
        interchange::audit(&model)
            .unwrap()
            .field("status")
            .unwrap()
            .text(),
        Ok("valid")
    );
    recipe.bounds = [[2., 39.], [2., 9.5]];
    let confined = build(&recipe).unwrap();
    assert_eq!(
        interchange::audit(&confined)
            .unwrap()
            .field("status")
            .unwrap()
            .text(),
        Ok("valid")
    );
    verify_split_wall_traces(&confined, &recipe);
    let mut protruding = recipe;
    protruding.spans[0][2][0] += 20.;
    assert!(build(&protruding).is_err());
}

#[test]
fn existing_rectangular_cut_replays_to_the_historical_bytes() {
    // FNV-1a digest of the complete serialized model before alternative enclosures.
    let model = build(&rectangle("cut")).unwrap();
    let digest = model
        .to_string()
        .bytes()
        .fold(0xcbf29ce484222325_u64, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
        });
    assert_eq!(digest, 0x0d9d37fdb7ce6bcb);
}

/// Reconstruct both ends of each stored wall independently from stock controls.
/// One common scale per row is required: individual projective point matches
/// would permit different weights and a different rational curve.
fn verify_split_wall_traces(
    model: &solidcraft_trivariate::json::Json,
    recipe: &FaceProfileExtrusion,
) {
    use num_rational::BigRational as Q;
    use solidcraft_trivariate::exact::bezier::split;
    use std::collections::BTreeSet;

    let canonical = |mut row: Vec<[Q; 3]>| {
        let w = row[0][2].clone();
        for p in &mut row {
            for c in p {
                *c /= &w;
            }
        }
        row
    };
    let half = Q::new(1.into(), 2.into());
    let mut expected = BTreeSet::new();
    for (i, span) in recipe.spans.iter().enumerate() {
        let original: Vec<_> = span
            .iter()
            .map(|p| p.map(|x| Q::new(((x * 1e9).round() as i64).into(), 1_000_000_000.into())))
            .collect();
        let (a, b) = split(&original, &half);
        for half_arc in [a, b] {
            if i == 0 {
                let (l, r) = split(&half_arc, &half);
                expected.extend([canonical(l), canonical(r)]);
            } else {
                expected.insert(canonical(half_arc));
            }
        }
    }
    for z in [5, 6] {
        let mut observed = BTreeSet::new();
        for block in model.field("blocks").unwrap().items().unwrap() {
            let controls = block.field("controls").unwrap().items().unwrap();
            for offset in 0..4 {
                let mut row = Vec::new();
                for h in controls.iter().skip(offset).step_by(4) {
                    let p = h
                        .items()
                        .unwrap()
                        .iter()
                        .map(|v| v.number::<i64>().unwrap())
                        .collect::<Vec<_>>();
                    if i128::from(p[2]) != i128::from(z) * i128::from(p[3]) {
                        break;
                    }
                    row.push([p[0], p[1], p[3]].map(|x| Q::from_integer(x.into())));
                }
                if row.len() * 4 == controls.len() {
                    observed.insert(canonical(row.clone()));
                    row.reverse();
                    observed.insert(canonical(row));
                }
            }
        }
        assert!(
            expected.is_subset(&observed),
            "source spline traces at z={z}"
        );
    }
}

#[test]
fn section_stock_must_equal_the_requested_prism_in_the_face_frame() {
    use solidcraft_trivariate::{
        face_profile_extrusion::verify_section_enclosure, json::parse,
        section_patches::NativeFeature,
    };
    let mut seed = 0x5e17_9ea1_u64;
    for i in 0..54 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let x = (seed % 47) as i32 - 24;
        let y = ((seed >> 8) % 35) as i32 - 17;
        let scale = 1 + ((seed >> 16) % 7) as i32;
        let (w, d, h) = (10 * scale, 8 * scale, 6 * scale);
        let poly = [[x, y], [x + w, y], [x + w, y + d], [x, y + d]];
        let make = |vertices: [[i32; 2]; 4]| {
            let recipe = parse(&format!(
                r#"{{"family":"sketch_layers_v2","base_operation_id":"stock",
                "outer":{{"id":"outline","vertices":{vertices:?},"entity_ids":["a","b","c","d"]}},
                "operations":[],"height_mm":{h}}}"#
            ))
            .unwrap();
            NativeFeature::new("stock".into(), recipe).unwrap()
        };
        let feature = make(poly);
        let initial = feature.revision();
        let size = [w, d, h].map(f64::from);
        let normal = i % 3;
        let u = (normal + 1) % 3;
        let v = (normal + 2) % 3;
        let mut frame = [[0.; 3]; 4];
        frame[0] = [x, y, 0].map(f64::from);
        frame[0][normal] += size[normal];
        frame[1][u] = 1.;
        frame[2][v] = 1.;
        frame[3][normal] = 1.;
        let bounds = [[0., size[u]], [0., size[v]]];
        verify_section_enclosure(&feature, frame, bounds, size[normal]).unwrap();
        assert!(verify_section_enclosure(&feature, frame, bounds, size[normal] + 1.).is_err());
        let mut trapezoid = poly;
        trapezoid[2][0] -= scale;
        assert!(verify_section_enclosure(&make(trapezoid), frame, bounds, size[normal]).is_err());
        assert_eq!(feature.revision(), initial);
    }
}
