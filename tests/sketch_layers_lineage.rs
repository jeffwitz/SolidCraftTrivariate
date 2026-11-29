use solidcraft_trivariate::{interchange, json};

fn recipe(outer: &str, operations: &str, base: &str, height: i32) -> String {
    format!(
        r#"{{"family":"sketch_layers_v2","base_operation_id":"{base}","outer":{outer},"operations":[{operations}],"height_mm":{height}}}"#
    )
}

fn rectangle(id: &str, vertices: &str, entities: &str) -> String {
    format!(r#"{{"id":"{id}","vertices":{vertices},"entity_ids":{entities}}}"#)
}

fn build(text: &str) -> json::Json {
    interchange::build(&json::parse(text).unwrap()).unwrap()
}

fn lineage_rows(model: &json::Json) -> Vec<(String, String, Option<String>)> {
    model
        .field("design_faces")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|face| {
            let lineage = face.field("lineage").unwrap();
            (
                lineage
                    .field("operation_id")
                    .unwrap()
                    .text()
                    .unwrap()
                    .to_owned(),
                lineage.field("role").unwrap().text().unwrap().to_owned(),
                lineage
                    .field("sketch_entity_id")
                    .ok()
                    .map(|id| id.text().unwrap().to_owned()),
            )
        })
        .collect()
}

fn sorted_lineage_rows(model: &json::Json) -> Vec<(String, String, Option<String>)> {
    let mut rows = lineage_rows(model);
    rows.sort();
    rows
}

#[test]
fn strict_v2_carries_segment_ids_through_loop_rotation_reversal_and_rigid_changes() {
    let vertices = [[0, 0], [20, 0], [20, 12], [0, 12]];
    let entities = ["bottom", "right", "top", "left"];
    let encode_points = |points: &[[i32; 2]]| {
        format!(
            "[{}]",
            points
                .iter()
                .map(|p| format!("[{},{}]", p[0], p[1]))
                .collect::<Vec<_>>()
                .join(",")
        )
    };
    let encode_ids = |ids: &[&str]| {
        format!(
            "[{}]",
            ids.iter()
                .map(|id| format!("\"{id}\""))
                .collect::<Vec<_>>()
                .join(",")
        )
    };
    let make = |points: &[[i32; 2]], ids: &[&str], height: i32| {
        let outer = rectangle("stock", &encode_points(points), &encode_ids(ids));
        build(&recipe(&outer, "", "stock-op", height))
    };

    let base = make(&vertices, &entities, 10);
    let cyclic_points = [vertices[2], vertices[3], vertices[0], vertices[1]];
    let cyclic_ids = [entities[2], entities[3], entities[0], entities[1]];
    let cyclic = make(&cyclic_points, &cyclic_ids, 10);
    let reversed_points = [vertices[3], vertices[2], vertices[1], vertices[0]];
    let reversed_ids = [entities[2], entities[1], entities[0], entities[3]];
    let reversed = make(&reversed_points, &reversed_ids, 10);

    let translated = vertices.map(|[x, y]| [x + 17, y - 9]);
    let translated = make(&translated, &entities, 10);
    let rotated = vertices.map(|[x, y]| [-y, x]);
    let rotated = make(&rotated, &entities, 10);
    let scaled = vertices.map(|[x, y]| [2 * x, 2 * y]);
    let scaled = make(&scaled, &entities, 20);

    let expected = sorted_lineage_rows(&base);
    for model in [&cyclic, &reversed, &translated, &rotated, &scaled] {
        assert_eq!(sorted_lineage_rows(model), expected);
        assert_eq!(
            interchange::audit(model)
                .unwrap()
                .field("status")
                .unwrap()
                .text()
                .unwrap(),
            "valid"
        );
    }
    let mut source_entities = lineage_rows(&base)
        .into_iter()
        .filter_map(|(_, role, entity)| (role == "lateral").then_some(entity).flatten())
        .collect::<Vec<_>>();
    source_entities.sort();
    let mut expected_entities = entities.map(str::to_owned);
    expected_entities.sort();
    assert_eq!(source_entities, expected_entities);
}

#[test]
fn v2_assigns_operation_roles_and_preserves_the_v1_partition_geometry() {
    let outer = rectangle(
        "stock",
        "[[0,0],[120,0],[120,60],[0,60]]",
        "[\"o0\",\"o1\",\"o2\",\"o3\"]",
    );
    let through = format!(
        r#"{{"operation_id":"through-op","id":"through","vertices":[[10,10],[22,10],[22,22],[10,22]],"entity_ids":["t0","t1","t2","t3"],"z_interval_mm":[0,10],"operation":"remove"}}"#
    );
    let pocket = format!(
        r#"{{"operation_id":"pocket-op","id":"pocket","vertices":[[70,20],[90,20],[90,40],[70,40]],"entity_ids":["p0","p1","p2","p3"],"z_interval_mm":[0,5],"operation":"remove"}}"#
    );
    let recipe_v2 = recipe(&outer, &format!("{through},{pocket}"), "stock-op", 10);
    let model_v2 = build(&recipe_v2);
    let faces = model_v2.field("design_faces").unwrap().items().unwrap();
    assert!(faces.iter().all(|face| face.field("lineage").is_ok()));
    let rows = lineage_rows(&model_v2);
    for id in ["o0", "o1", "o2", "o3"] {
        assert!(rows.contains(&("stock-op".into(), "lateral".into(), Some(id.into()))));
    }
    for id in ["t0", "t1", "t2", "t3"] {
        assert!(rows.contains(&("through-op".into(), "through_wall".into(), Some(id.into()))));
    }
    for id in ["p0", "p1", "p2", "p3"] {
        assert!(rows.contains(&("pocket-op".into(), "pocket_wall".into(), Some(id.into()))));
    }
    assert!(rows.contains(&("pocket-op".into(), "pocket_floor".into(), None)));
    assert!(interchange::audit(&model_v2).is_ok());

    let recipe_v1 = format!(
        r#"{{"family":"sketch_boolean_layers_v1","outer":{{"id":"stock","vertices":[[0,0],[120,0],[120,60],[0,60]]}},"operations":[{{"id":"through","vertices":[[10,10],[22,10],[22,22],[10,22]],"z_interval_mm":[0,10],"operation":"remove"}},{{"id":"pocket","vertices":[[70,20],[90,20],[90,40],[70,40]],"z_interval_mm":[0,5],"operation":"remove"}}],"height_mm":10}}"#
    );
    let model_v1 = build(&recipe_v1);
    assert_eq!(
        model_v1.field("blocks").unwrap(),
        model_v2.field("blocks").unwrap()
    );
    assert_eq!(
        model_v1.field("topology").unwrap(),
        model_v2.field("topology").unwrap()
    );
    assert!(model_v1
        .field("design_faces")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .all(|face| face.field("lineage").is_err()));
}

#[test]
fn v2_requires_every_stable_operation_and_entity_id() {
    let good = recipe(
        &rectangle(
            "stock",
            "[[0,0],[20,0],[20,12],[0,12]]",
            "[\"a\",\"b\",\"c\",\"d\"]",
        ),
        "",
        "stock-op",
        10,
    );
    let missing_base = good.replace(",\"base_operation_id\":\"stock-op\"", "");
    assert_eq!(
        interchange::build(&json::parse(&missing_base).unwrap()).unwrap_err(),
        "LineageUnavailable"
    );
    let missing_entity = good.replace(",\"entity_ids\":[\"a\",\"b\",\"c\",\"d\"]", "");
    assert_eq!(
        interchange::build(&json::parse(&missing_entity).unwrap()).unwrap_err(),
        "LineageUnavailable"
    );
    let duplicate_entity = good.replace("\"a\",\"b\",\"c\",\"d\"", "\"a\",\"a\",\"c\",\"d\"");
    assert!(interchange::build(&json::parse(&duplicate_entity).unwrap()).is_err());
    let wrong_cardinality = good.replace("\"a\",\"b\",\"c\",\"d\"", "\"a\",\"b\",\"c\"");
    assert!(interchange::build(&json::parse(&wrong_cardinality).unwrap()).is_err());

    let outer = rectangle(
        "stock",
        "[[0,0],[20,0],[20,12],[0,12]]",
        "[\"a\",\"b\",\"c\",\"d\"]",
    );
    let pocket = r#"{"operation_id":"pocket-op","id":"pocket","vertices":[[5,3],[10,3],[10,8],[5,8]],"entity_ids":["p0","p1","p2","p3"],"z_interval_mm":[0,5],"operation":"remove"}"#;
    let operation_recipe = recipe(&outer, pocket, "stock-op", 10);
    let missing_operation_id = operation_recipe.replace("\"operation_id\":\"pocket-op\",", "");
    assert_eq!(
        interchange::build(&json::parse(&missing_operation_id).unwrap()).unwrap_err(),
        "LineageUnavailable"
    );
    let missing_operation_entities =
        operation_recipe.replace(",\"entity_ids\":[\"p0\",\"p1\",\"p2\",\"p3\"]", "");
    assert_eq!(
        interchange::build(&json::parse(&missing_operation_entities).unwrap()).unwrap_err(),
        "LineageUnavailable"
    );
}
