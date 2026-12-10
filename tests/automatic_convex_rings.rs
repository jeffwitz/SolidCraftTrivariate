use solidcraft_trivariate::{
    interchange::{audit, build, plan_sketch},
    json::{parse, Json},
};

#[test]
fn two_polygon_holes_need_no_construction_field() {
    let corpus = parse(include_str!(
        "../docs/results/sketch-planner-polygon-evaluation/cases.json"
    ))
    .unwrap();
    let mut recipe = corpus
        .field("cases")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .find(|case| case.field("id").unwrap().text().unwrap() == "seeded_convex_10")
        .unwrap()
        .field("recipe")
        .unwrap()
        .clone();
    if let Json::Object(fields) = &mut recipe {
        fields.remove("construction");
    }
    let plan = plan_sketch(&recipe).unwrap();
    assert_eq!(
        plan.field("method").unwrap().text().unwrap(),
        "separated_convex_quad_rings"
    );
    let model = build(&recipe).unwrap();
    assert_eq!(model.field("partition_plan").unwrap(), &plan);
    let report = audit(&model).unwrap();
    assert_eq!(
        report.field("volume_exact_mm3").unwrap(),
        &parse("[24954264,1]").unwrap()
    );
    // Both dodecagonal through holes require at least twelve ring cells each.
    assert_eq!(
        report.field("blocks").unwrap().number::<usize>().unwrap(),
        24
    );
}

#[test]
fn historical_guides_and_automatic_partition_preserve_material_volume() {
    // Independent polygon areas (shoelace) multiplied by their occupied heights.
    for (name, expected) in [
        ("04", 31_215_600_i64),
        ("10", 24_954_264),
        ("13", 33_188_016),
        ("19", 49_899_712),
        ("28", 44_417_600),
    ] {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(format!(
            "tests/references/guided_convex_rings/seeded_convex_{name}.guided.recipe.json"
        ));
        let mut recipe = parse(&std::fs::read_to_string(path).unwrap()).unwrap();
        for guided in [true, false] {
            if !guided {
                let Json::Object(fields) = &mut recipe else {
                    panic!("expected recipe object")
                };
                assert!(fields.remove("construction").is_some());
            }
            let model = build(&recipe).unwrap();
            let report = audit(&model).unwrap();
            assert_eq!(report.field("status").unwrap().text().unwrap(), "valid");
            let ratio = report.field("volume_exact_mm3").unwrap().items().unwrap();
            let numerator = ratio[0].number::<i64>().unwrap();
            let denominator = ratio[1].number::<i64>().unwrap();
            assert!(denominator > 0);
            assert_eq!(
                numerator,
                expected * denominator,
                "case {name}, guided={guided}"
            );
        }
    }
}
