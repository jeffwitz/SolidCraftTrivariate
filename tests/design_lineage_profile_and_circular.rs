use solidcraft_trivariate::{interchange, json};

fn circular_recipe(dx: i32, dy: i32) -> json::Json {
    let source = format!(
        r#"{{
      "family":"polygon_circular_bores_v2",
      "base_operation_id":"feature:base:stable",
      "outer":{{"id":"outline","vertices":[
        {{"id":"v0","xy_mm":[{},{}]}},
        {{"id":"v1","xy_mm":[{},{}]}},
        {{"id":"v2","xy_mm":[{},{}]}},
        {{"id":"v3","xy_mm":[{},{}]}}
      ],"entity_ids":["side-0","side-1","side-2","side-3"]}},
      "bores":[{{"id":"bore_a","operation_id":"feature:bore:stable","entity_id":"circle-a","center_mm":[{},{}],"radius_mm":6,"guard_mm":12}}],
      "height_mm":6,"top_shift_mm":[0,0]
    }}"#,
        -24 + dx,
        -16 + dy,
        24 + dx,
        -16 + dy,
        24 + dx,
        16 + dy,
        -24 + dx,
        16 + dy,
        dx,
        dy,
    );
    json::parse(&source).unwrap()
}

#[test]
fn circular_v2_keeps_declared_edge_and_bore_identity_under_translation() {
    let model = interchange::build(&circular_recipe(0, 0)).unwrap();
    let mut legacy = circular_recipe(0, 0);
    if let json::Json::Object(fields) = &mut legacy {
        fields.insert(
            "family".into(),
            json::Json::String("polygon_circular_bores_v1".into()),
        );
        fields.remove("base_operation_id");
        let json::Json::Object(outer) = fields.get_mut("outer").unwrap() else {
            unreachable!()
        };
        outer.remove("entity_ids");
        let json::Json::Array(bores) = fields.get_mut("bores").unwrap() else {
            unreachable!()
        };
        let json::Json::Object(bore) = &mut bores[0] else {
            unreachable!()
        };
        bore.remove("operation_id");
        bore.remove("entity_id");
    }
    let legacy_model = interchange::build(&legacy).unwrap();
    assert_eq!(
        model.field("blocks").unwrap(),
        legacy_model.field("blocks").unwrap()
    );
    assert!(legacy_model
        .field("design_faces")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .all(|face| face.field("lineage").is_err()));
    assert_eq!(
        model.field("schema").unwrap().text(),
        Ok("polygon_circular_bores_v2")
    );
    let faces = model.field("design_faces").unwrap().items().unwrap();
    assert!(!faces.is_empty());
    for face in faces {
        assert!(face.field("lineage").is_ok());
        assert!(face.field("lineage").unwrap().field("operation_id").is_ok());
    }
    let mut outer_entities = Vec::new();
    let mut bore_entities = Vec::new();
    for face in faces {
        let key = face.field("lineage").unwrap();
        match key.field("role").unwrap().text().unwrap() {
            "lateral" => outer_entities.push(
                key.field("sketch_entity_id")
                    .unwrap()
                    .text()
                    .unwrap()
                    .to_owned(),
            ),
            "bore_wall" => bore_entities.push(
                key.field("sketch_entity_id")
                    .unwrap()
                    .text()
                    .unwrap()
                    .to_owned(),
            ),
            "cap_start" | "cap_end" => assert_eq!(
                key.field("operation_id").unwrap().text(),
                Ok("feature:base:stable")
            ),
            other => panic!("unexpected role {other}"),
        }
    }
    outer_entities.sort();
    outer_entities.dedup();
    bore_entities.sort();
    bore_entities.dedup();
    assert_eq!(outer_entities, ["side-0", "side-1", "side-2", "side-3"]);
    assert_eq!(bore_entities, ["circle-a"]);
    assert_eq!(
        interchange::audit(&model)
            .unwrap()
            .field("status")
            .unwrap()
            .text(),
        Ok("valid")
    );
    let shifted = interchange::build(&circular_recipe(7, -5)).unwrap();
    let lineages = |m: &json::Json| {
        m.field("design_faces")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|face| face.field("lineage").unwrap().clone())
            .collect::<Vec<_>>()
    };
    assert_eq!(lineages(&model), lineages(&shifted));

    let mut cyclic = circular_recipe(0, 0);
    if let json::Json::Object(fields) = &mut cyclic {
        let json::Json::Object(outer) = fields.get_mut("outer").unwrap() else {
            unreachable!()
        };
        let json::Json::Array(vertices) = outer.get_mut("vertices").unwrap() else {
            unreachable!()
        };
        vertices.rotate_left(2);
        let json::Json::Array(entity_ids) = outer.get_mut("entity_ids").unwrap() else {
            unreachable!()
        };
        entity_ids.rotate_left(2);
    }
    let cyclic_model = interchange::build(&cyclic).unwrap();
    assert_eq!(lineages(&model), lineages(&cyclic_model));

    let mut reversed = circular_recipe(0, 0);
    if let json::Json::Object(fields) = &mut reversed {
        let json::Json::Object(outer) = fields.get_mut("outer").unwrap() else {
            unreachable!()
        };
        let json::Json::Array(vertices) = outer.get_mut("vertices").unwrap() else {
            unreachable!()
        };
        vertices.reverse();
        let json::Json::Array(entity_ids) = outer.get_mut("entity_ids").unwrap() else {
            unreachable!()
        };
        entity_ids.clone_from(&vec![
            entity_ids[2].clone(),
            entity_ids[1].clone(),
            entity_ids[0].clone(),
            entity_ids[3].clone(),
        ]);
    }
    let reversed_model = interchange::build(&reversed).unwrap();
    assert_eq!(lineages(&model), lineages(&reversed_model));
}

#[test]
fn circular_v2_rejects_missing_or_duplicate_entity_ids() {
    let missing = json::parse(r#"{"family":"polygon_circular_bores_v2","base_operation_id":"base","outer":{"id":"o","vertices":[{"id":"a","xy_mm":[0,0]},{"id":"b","xy_mm":[20,0]},{"id":"c","xy_mm":[20,20]},{"id":"d","xy_mm":[0,20]}]},"bores":[{"id":"b","operation_id":"op","entity_id":"circle","center_mm":[10,10],"radius_mm":2,"guard_mm":4}],"height_mm":4,"top_shift_mm":[0,0]}"#).unwrap();
    assert!(interchange::build(&missing).is_err());
    let duplicate = json::parse(r#"{"family":"polygon_circular_bores_v2","base_operation_id":"base","outer":{"id":"o","vertices":[{"id":"a","xy_mm":[0,0]},{"id":"b","xy_mm":[20,0]},{"id":"c","xy_mm":[20,20]},{"id":"d","xy_mm":[0,20]}],"entity_ids":["same","same","c","d"]},"bores":[{"id":"b","operation_id":"op","entity_id":"circle","center_mm":[10,10],"radius_mm":2,"guard_mm":4}],"height_mm":4,"top_shift_mm":[0,0]}"#).unwrap();
    assert!(interchange::build(&duplicate).is_err());
}
