use solidcraft_trivariate::{interchange, json};

fn point([x, y]: [i32; 2]) -> String {
    format!("[{x},{y}]")
}

fn points(vertices: &[[i32; 2]]) -> String {
    format!(
        "[{}]",
        vertices
            .iter()
            .copied()
            .map(point)
            .collect::<Vec<_>>()
            .join(",")
    )
}

fn ids(prefix: &str) -> String {
    format!("[\"{prefix}-0\",\"{prefix}-1\",\"{prefix}-2\",\"{prefix}-3\"]")
}

fn transform_point(point: [i32; 2], variant: usize, scale: i32) -> [i32; 2] {
    match variant % 3 {
        0 => [point[0] * scale, point[1] * scale],
        1 => [point[0] * scale + 17, point[1] * scale - 13],
        _ => [-point[1] * scale + 9, point[0] * scale + 21],
    }
}

fn recipe(seed: i32, variant: usize) -> json::Json {
    let width = 48 + seed % 23;
    let height = 36 + seed % 19;
    let depth = 15 + seed % 7;
    let x0 = width / 3;
    let x1 = 2 * width / 3;
    let y0 = height / 3;
    let y1 = 2 * height / 3;
    let scale = if variant % 3 == 2 { 2 } else { 1 };
    let outer = [[0, 0], [width, 0], [width, height], [0, height]]
        .map(|p| transform_point(p, variant, scale));
    let pocket =
        [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|p| transform_point(p, variant, scale));
    let height_mm = depth * scale;
    json::parse(&format!(
        "{{\"family\":\"sketch_layers_v2\",\"base_operation_id\":\"stock-op\",\
        \"outer\":{{\"id\":\"stock\",\"vertices\":{},\"entity_ids\":{}}},\
        \"operations\":[{{\"id\":\"pocket\",\"vertices\":{},\"z_interval_mm\":[0,{}],\
        \"operation\":\"remove\",\"operation_id\":\"pocket-op\",\"entity_ids\":{}}}],\
        \"height_mm\":{},\"nurbs_partition\":\"optimize\"}}",
        points(&outer),
        ids("outer"),
        points(&pocket),
        height_mm,
        ids("cut"),
        height_mm,
    ))
    .unwrap()
}

fn validate_lineage(model: &json::Json) {
    let patches = model.field("nurbs_patches").unwrap().items().unwrap();
    assert!(!patches.is_empty());
    let mut found = std::collections::BTreeSet::new();
    for patch in patches {
        let cells = patch.field("cells").unwrap().items().unwrap();
        let lineage = patch.field("boundary_lineage").unwrap().items().unwrap();
        assert_eq!(cells.len(), lineage.len());
        for (cell, record) in cells.iter().zip(lineage) {
            assert_eq!(cell, record.field("cell").unwrap());
            let rotation = record
                .field("source_xy_rotation")
                .unwrap()
                .number::<usize>()
                .unwrap();
            assert!(rotation < 4);
            for side in record.field("exterior_sides").unwrap().items().unwrap() {
                let operation = side.field("operation_id").unwrap().text().unwrap();
                assert!(operation == "stock-op" || operation == "pocket-op");
                if let Ok(entity) = side.field("sketch_entity_id") {
                    found.insert(entity.text().unwrap().to_owned());
                }
            }
        }
    }
    let expected = (0..4)
        .map(|i| format!("outer-{i}"))
        .chain((0..4).map(|i| format!("cut-{i}")))
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(found, expected);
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

#[test]
fn seeded_v2_patch_assemblies_retain_source_ids_under_rigid_and_scale_changes() {
    for seed in 0..50 {
        for variant in 0..3 {
            let model = interchange::build(&recipe(seed, variant)).unwrap();
            validate_lineage(&model);
        }
    }
}

#[test]
fn v2_patch_assembly_refuses_missing_source_entity_identity() {
    let mut input = recipe(3, 0);
    let json::Json::Object(fields) = &mut input else {
        unreachable!();
    };
    let json::Json::Object(outer) = fields.get_mut("outer").unwrap() else {
        unreachable!();
    };
    outer.remove("entity_ids");
    assert_eq!(interchange::build(&input), Err("LineageUnavailable"));
}
