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
