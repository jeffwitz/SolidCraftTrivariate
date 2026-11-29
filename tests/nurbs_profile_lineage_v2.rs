use solidcraft_trivariate::{interchange, json};

fn fixture() -> json::Json {
    json::parse(include_str!(
        "references/nurbs_profile_lineage_v2.recipe.json"
    ))
    .unwrap()
}

fn span_map(model: &json::Json) -> Vec<json::Json> {
    model
        .field("partition_plan")
        .unwrap()
        .field("source_domain_map")
        .unwrap()
        .items()
        .unwrap()
        .to_vec()
}

fn fraction(numerator: i64, denominator: i64) -> json::Json {
    json::Json::Object(
        [
            (
                "numerator".into(),
                json::Json::Number(numerator.to_string()),
            ),
            (
                "denominator".into(),
                json::Json::Number(denominator.to_string()),
            ),
        ]
        .into_iter()
        .collect(),
    )
}

#[test]
fn nonuniform_multispan_rational_entity_builds_and_replays_without_polygonization() {
    let recipe = fixture();
    let model = interchange::build(&recipe).unwrap();
    assert_eq!(
        model.field("schema").unwrap().text().unwrap(),
        "sketch_layers_v2"
    );
    assert_eq!(
        model.field("outer").unwrap(),
        recipe.field("outer").unwrap()
    );
    let plan = model.field("partition_plan").unwrap();
    assert_eq!(
        plan.field("source_bezier_span_count")
            .unwrap()
            .number::<usize>()
            .unwrap(),
        4
    );
    assert_eq!(
        plan.field("curved_boundary_patch_count")
            .unwrap()
            .number::<usize>()
            .unwrap(),
        8
    );
    let domains = span_map(&model);
    assert_eq!(domains.len(), 8);
    assert_eq!(
        domains[6]
            .field("source_domain")
            .unwrap()
            .field("oriented_subinterval")
            .unwrap(),
        &json::Json::Array(vec![fraction(7, 1), fraction(17, 2)])
    );
    assert_eq!(
        domains[7]
            .field("source_domain")
            .unwrap()
            .field("oriented_subinterval")
            .unwrap(),
        &json::Json::Array(vec![fraction(17, 2), fraction(10, 1)])
    );
    assert!(model
        .field("design_faces")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .any(|f| {
            f.field("lineage")
                .unwrap()
                .field("role")
                .unwrap()
                .text()
                .unwrap()
                == "lateral"
                && f.field("lineage")
                    .unwrap()
                    .field("sketch_entity_id")
                    .unwrap()
                    .text()
                    .unwrap()
                    == "source-circle-curve"
                && f.field("source_domain").is_ok()
        }));
    assert_eq!(interchange::plan_sketch(&recipe).unwrap(), *plan);
    assert_eq!(
        interchange::audit(&model)
            .unwrap()
            .field("status")
            .unwrap()
            .text()
            .unwrap(),
        "valid"
    );
}

#[test]
fn source_domain_tampering_is_rejected_and_operation_refusal_is_atomic() {
    let recipe = fixture();
    let model = interchange::build(&recipe).unwrap();
    let mut tampered = model.clone();
    let json::Json::Object(model_fields) = &mut tampered else {
        unreachable!()
    };
    let json::Json::Object(plan_fields) = model_fields.get_mut("partition_plan").unwrap() else {
        unreachable!()
    };
    let json::Json::Array(rows) = plan_fields.get_mut("source_domain_map").unwrap() else {
        unreachable!()
    };
    let json::Json::Object(first) = &mut rows[0] else {
        unreachable!()
    };
    first.insert("source_domain".into(), json::Json::Null);
    assert!(interchange::audit(&tampered).is_err());

    let mut unsupported = recipe.clone();
    let json::Json::Object(fields) = &mut unsupported else {
        unreachable!()
    };
    fields.insert(
        "operations".into(),
        json::parse(r#"[{"id":"cut","operation":"remove"}]"#).unwrap(),
    );
    let before = unsupported.clone();
    assert!(interchange::build(&unsupported).is_err());
    assert_eq!(unsupported, before);
}

#[test]
fn clockwise_source_records_reversed_original_parameter_subintervals() {
    let mut recipe = fixture();
    let json::Json::Object(root) = &mut recipe else {
        unreachable!()
    };
    let json::Json::Object(outer) = root.get_mut("outer").unwrap() else {
        unreachable!()
    };
    let json::Json::Array(entities) = outer.get_mut("nurbs_entities").unwrap() else {
        unreachable!()
    };
    let json::Json::Object(entity) = &mut entities[0] else {
        unreachable!()
    };
    let json::Json::Array(controls) = entity.get_mut("controls").unwrap() else {
        unreachable!()
    };
    controls.reverse();
    let entity = json::parse(r#"{"degree":2,"knots":[0,0,0,3,3,7,7,9,9,10,10,10]}"#).unwrap();
    let json::Json::Object(entity_fields) = &mut entities[0] else {
        unreachable!()
    };
    entity_fields.insert("knots".into(), entity.field("knots").unwrap().clone());

    let model = interchange::build(&recipe).unwrap();
    assert!(model
        .field("partition_plan")
        .unwrap()
        .field("orientation_reversed")
        .unwrap()
        .bool()
        .unwrap());
    let first = &span_map(&model)[0];
    let domain = first.field("source_domain").unwrap();
    assert!(domain
        .field("orientation_reversed")
        .unwrap()
        .bool()
        .unwrap());
    assert_eq!(
        interchange::audit(&model)
            .unwrap()
            .field("status")
            .unwrap()
            .text()
            .unwrap(),
        "valid"
    );
}

#[test]
fn degree_five_curved_bezier_profile_is_admitted_as_a_real_curve() {
    let quadrants: [[[i64; 2]; 6]; 4] = [
        [[10, 0], [10, 3], [8, 6], [6, 8], [3, 10], [0, 10]],
        [[0, 10], [-3, 10], [-6, 8], [-8, 6], [-10, 3], [-10, 0]],
        [[-10, 0], [-10, -3], [-8, -6], [-6, -8], [-3, -10], [0, -10]],
        [[0, -10], [3, -10], [6, -8], [8, -6], [10, -3], [10, 0]],
    ];
    let mut controls = Vec::new();
    for (i, span) in quadrants.iter().enumerate() {
        for (j, point) in span.iter().enumerate() {
            if i > 0 && j == 0 {
                continue;
            }
            controls.push(format!("[{}, {}, 1]", point[0], point[1]));
        }
    }
    let mut knots = vec![0; 6];
    for k in 1..4 {
        knots.extend(std::iter::repeat_n(k, 5));
    }
    knots.extend(std::iter::repeat_n(4, 6));
    let recipe = json::parse(&format!(
        "{{\"family\":\"sketch_layers_v2\",\"base_operation_id\":\"outer-op\",\"outer\":{{\"id\":\"loop\",\"nurbs_entities\":[{{\"id\":\"degree-five-curve\",\"degree\":5,\"knots\":[{}],\"controls\":[{}]}}]}},\"operations\":[],\"height_mm\":3}}",
        knots.iter().map(i64::to_string).collect::<Vec<_>>().join(","), controls.join(",")
    )).unwrap();
    let model = interchange::build(&recipe).unwrap();
    assert_eq!(
        model
            .field("partition_plan")
            .unwrap()
            .field("source_bezier_span_count")
            .unwrap()
            .number::<usize>()
            .unwrap(),
        4
    );
    let blocks = model.field("blocks").unwrap().items().unwrap();
    assert!(blocks
        .iter()
        .any(|b| b.field("degrees").unwrap().items().unwrap()[0]
            .number::<usize>()
            .unwrap()
            == 5));
    let step = solidcraft_trivariate::step_boundary::export_step(&model).unwrap();
    assert!(step.contains("B_SPLINE_SURFACE") && step.contains("RATIONAL_B_SPLINE_SURFACE"));
    assert!(interchange::audit(&model).is_ok());
}

#[test]
fn source_nurbs_recipe_reaches_semantic_edge_preflight() {
    let model = interchange::build(&fixture()).unwrap();
    let chains = solidcraft_trivariate::edge_ops::request::classify_model(&model).unwrap();
    assert_eq!(chains.len(), 2);
    assert!(chains
        .iter()
        .all(|chain| chain.class == solidcraft_trivariate::edge_ops::EdgeClass::C));
}
