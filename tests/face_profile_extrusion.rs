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
        assert!(model
            .field("design_faces")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .all(|face| face.field("lineage").is_err()));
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
fn v2_recipe_requires_and_preserves_source_entity_lineage() {
    let source = r#"{
      "family":"face_profile_extrusion_v2",
      "operation_id":"feature:extrude:stable",
      "operation":"tool",
      "bounds_mm":[[0,10],[0,8]],
      "thickness_mm":6,
      "depth_mm":2,
      "tolerance_mm":0.000001,
      "frame":[[0,0,6],[1,0,0],[0,1,0],[0,0,1]],
      "spans":[
        {"entity_id":"edge-a","controls":[[3,2,1],[7,2,1]]},
        {"entity_id":"edge-b","controls":[[7,2,1],[7,6,1]]},
        {"entity_id":"edge-c","controls":[[7,6,1],[3,6,1]]},
        {"entity_id":"edge-d","controls":[[3,6,1],[3,2,1]]}
      ]
    }"#;
    let recipe = solidcraft_trivariate::json::parse(source).unwrap();
    let model = interchange::build(&recipe).unwrap();
    assert_eq!(
        model.field("blocks").unwrap(),
        &build(&rectangle("tool"))
            .unwrap()
            .field("blocks")
            .unwrap()
            .clone()
    );
    assert_eq!(
        model.field("schema").unwrap().text(),
        Ok("face_profile_extrusion_v2")
    );
    let faces = model.field("design_faces").unwrap().items().unwrap();
    assert!(!faces.is_empty());
    for face in faces {
        let lineage = face.field("lineage").unwrap();
        assert_eq!(
            lineage.field("operation_id").unwrap().text(),
            Ok("feature:extrude:stable")
        );
        assert!(lineage.field("role").is_ok());
    }
    let mut entities = faces
        .iter()
        .filter_map(|face| {
            face.field("lineage")
                .unwrap()
                .field("sketch_entity_id")
                .ok()
        })
        .map(|id| id.text().unwrap().to_owned())
        .collect::<Vec<_>>();
    entities.sort();
    entities.dedup();
    assert_eq!(entities, ["edge-a", "edge-b", "edge-c", "edge-d"]);
    assert_eq!(
        interchange::audit(&model)
            .unwrap()
            .field("status")
            .unwrap()
            .text(),
        Ok("valid")
    );
    let mut translated = recipe.clone();
    if let solidcraft_trivariate::json::Json::Object(fields) = &mut translated {
        let solidcraft_trivariate::json::Json::Array(spans) = fields.get_mut("spans").unwrap()
        else {
            unreachable!()
        };
        for span in spans {
            let solidcraft_trivariate::json::Json::Object(span) = span else {
                unreachable!()
            };
            let solidcraft_trivariate::json::Json::Array(controls) =
                span.get_mut("controls").unwrap()
            else {
                unreachable!()
            };
            for control in controls {
                let solidcraft_trivariate::json::Json::Array(h) = control else {
                    unreachable!()
                };
                let solidcraft_trivariate::json::Json::Number(xw) = &mut h[0] else {
                    unreachable!()
                };
                *xw = (xw.parse::<i64>().unwrap() + 11).to_string();
            }
        }
        let solidcraft_trivariate::json::Json::Array(bounds) = fields.get_mut("bounds_mm").unwrap()
        else {
            unreachable!()
        };
        for interval in bounds.iter_mut().take(1) {
            let solidcraft_trivariate::json::Json::Array(values) = interval else {
                unreachable!()
            };
            for value in values {
                let solidcraft_trivariate::json::Json::Number(n) = value else {
                    unreachable!()
                };
                *n = (n.parse::<i64>().unwrap() + 11).to_string();
            }
        }
    }
    let moved = interchange::build(&translated).unwrap();
    let lineage = |m: &solidcraft_trivariate::json::Json| {
        m.field("design_faces")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|f| f.field("lineage").unwrap().clone())
            .collect::<Vec<_>>()
    };
    assert_eq!(lineage(&model), lineage(&moved));

    let mut rotated = recipe.clone();
    if let solidcraft_trivariate::json::Json::Object(fields) = &mut rotated {
        let solidcraft_trivariate::json::Json::Array(spans) = fields.get_mut("spans").unwrap()
        else {
            unreachable!()
        };
        spans.rotate_left(2);
    }
    let reindexed = interchange::build(&rotated).unwrap();
    let canonical_lineage = |m: &solidcraft_trivariate::json::Json| {
        let mut entries = m
            .field("design_faces")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|f| f.field("lineage").unwrap().to_string())
            .collect::<Vec<_>>();
        entries.sort();
        entries.dedup();
        entries
    };
    assert_eq!(canonical_lineage(&model), canonical_lineage(&reindexed));

    for operation in ["cut", "add"] {
        let mut variant = recipe.clone();
        if let solidcraft_trivariate::json::Json::Object(fields) = &mut variant {
            fields.insert(
                "operation".into(),
                solidcraft_trivariate::json::Json::String(operation.into()),
            );
        }
        let outcome = interchange::build(&variant).unwrap();
        assert_eq!(
            outcome.field("blocks").unwrap(),
            build(&rectangle(operation))
                .unwrap()
                .field("blocks")
                .unwrap()
        );
        assert_eq!(
            interchange::audit(&outcome)
                .unwrap()
                .field("status")
                .unwrap()
                .text(),
            Ok("valid")
        );
    }
}

#[test]
fn v2_recipe_rejects_missing_or_duplicate_entity_ids_atomically() {
    let source = r#"{"family":"face_profile_extrusion_v2","operation_id":"op","operation":"tool","bounds_mm":[[0,10],[0,8]],"thickness_mm":6,"depth_mm":2,"tolerance_mm":0.000001,"frame":[[0,0,6],[1,0,0],[0,1,0],[0,0,1]],"spans":[{"entity_id":"same","controls":[[3,2,1],[7,2,1]]},{"entity_id":"same","controls":[[7,2,1],[7,6,1]]},{"entity_id":"edge-c","controls":[[7,6,1],[3,6,1]]},{"entity_id":"edge-d","controls":[[3,6,1],[3,2,1]]}]}"#;
    let recipe = solidcraft_trivariate::json::parse(source).unwrap();
    assert!(interchange::build(&recipe).is_err());
}
