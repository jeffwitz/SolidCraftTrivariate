//! Input-only census recipes; no census predicates are used to choose cases.
use solidcraft_trivariate::json::{self, Json};

pub fn placed(source: Json, rotation: usize, scale: i64, translation: [i64; 3]) -> Json {
    let rotations = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
        [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
        [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
        [[1, 0, 0], [0, 0, -1], [0, 1, 0]],
    ];
    let matrix = rotations[rotation].map(|row| row.map(|v| v * scale));
    json::parse(&format!(r#"{{"family":"affine_image_v1","source":{source},"transform":{{"matrix":{matrix:?},"translation":{translation:?},"denominator":1}}}}"#)).unwrap()
}

pub fn plate(width: i64, height: i64, depth: i64, center: [i64; 2], radius: i64, id: &str) -> Json {
    let controls = [
        (1, 0, 1),
        (1, 1, 1),
        (0, 2, 2),
        (-2, 2, 2),
        (-4, 0, 4),
        (-4, -4, 4),
        (0, -8, 8),
        (8, -8, 8),
        (16, 0, 16),
    ]
    .map(|(x, y, w)| {
        format!(
            "[{},{},{w}]",
            center[0] * w + radius * x,
            center[1] * w + radius * y
        )
    })
    .join(",");
    json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"{id}","outer":{{"id":"outline","vertices":[[0,0],[{width},0],[{width},{height}],[0,{height}]],"entity_ids":["outer-0","outer-1","outer-2","outer-3"]}},"operations":[{{"id":"bore","operation_id":"bore-op","operation":"remove","z_interval_mm":[0,{depth}],"nurbs_entities":[{{"id":"bore-curve","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{controls}]}}]}}],"height_mm":{depth}}}"#)).unwrap()
}

/// Exactly the source PRNG and placements from the existing multiblock test.
pub fn multiblock() -> Vec<(String, Json, Json)> {
    let mut state = 0x5eed_2026_1201_u64;
    let mut next = |limit: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 33) % limit) as i64
    };
    (0..50)
        .map(|case| {
            let width = 32 + 4 * next(5);
            let height = 32 + 4 * next(5);
            let depth = 8 + next(9);
            let center = [width / 2 + next(3) - 1, height / 2 + next(3) - 1];
            let radius = 3 + next(4);
            let scale = 1 + next(3);
            let translation = [next(31) - 15, next(31) - 15, next(31) - 15];
            let source = plate(
                width,
                height,
                depth,
                center,
                radius,
                &format!("generated-stock-{case}"),
            );
            (
                format!("multiblock-{case:02}"),
                source.clone(),
                placed(source, case % 6, scale, translation),
            )
        })
        .collect()
}

pub fn polygon(id: &str, vertices: &[[i64; 2]]) -> Json {
    let entities = (0..vertices.len())
        .map(|i| format!("\"{id}-edge-{i}\""))
        .collect::<Vec<_>>()
        .join(",");
    json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"{id}-op","outer":{{"id":"{id}-outline","vertices":{vertices:?},"entity_ids":[{entities}]}},"operations":[],"height_mm":8}}"#)).unwrap()
}

pub fn named() -> Vec<(String, Json)> {
    let mut cases = vec![
        (
            "named-perforated-plate".into(),
            plate(40, 40, 12, [20, 20], 5, "stock-op"),
        ),
        (
            "convex-triangle".into(),
            polygon("triangle", &[[0, 0], [20, 0], [0, 16]]),
        ),
        (
            "convex-pentagon".into(),
            polygon("pentagon", &[[0, 0], [18, 0], [24, 12], [12, 24], [0, 18]]),
        ),
        (
            "reentrant-l".into(),
            polygon(
                "l",
                &[[0, 0], [30, 0], [30, 10], [10, 10], [10, 30], [0, 30]],
            ),
        ),
        (
            "reentrant-u".into(),
            polygon(
                "u",
                &[
                    [0, 0],
                    [30, 0],
                    [30, 30],
                    [20, 30],
                    [20, 10],
                    [10, 10],
                    [10, 30],
                    [0, 30],
                ],
            ),
        ),
        (
            "nurbs-outer-circle".into(),
            json::parse(include_str!("nurbs_profile_lineage_v2.recipe.json")).unwrap(),
        ),
    ];
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/solidcraft_direct_records/vrep_evidence");
    let mut paths = std::fs::read_dir(root)
        .unwrap()
        .map(|p| p.unwrap().path())
        .collect::<Vec<_>>();
    paths.sort();
    for path in paths {
        let name = path.file_name().unwrap().to_str().unwrap();
        if name.starts_with("v2_") {
            let source =
                json::parse(&std::fs::read_to_string(path.join("recipe.json")).unwrap()).unwrap();
            cases.push((name.into(), source));
        }
    }
    cases
}
