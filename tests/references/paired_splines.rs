//! Rebuild from both sketches. No saved control net or region index is used.
use solidcraft_trivariate::{
    json::Json,
    section_patches::{NativeFeature, TransverseProfileRequest},
};
pub fn request(depth: i64) -> (Json, NativeFeature, TransverseProfileRequest) {
    use solidcraft_trivariate::{exact::bezier::Q, json::parse, section_patches::PocketFrame};
    let input = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    let f = NativeFeature::new("clearance".into(), input.field("base").unwrap().clone()).unwrap();
    let face = f
        .body()
        .split_edge_face_regions()
        .unwrap()
        .iter()
        .position(|&i| {
            f.body().boundary_regions[i]
                .lineage
                .field("sketch_entity_id")
                .and_then(|v| v.text())
                == Ok("l1")
        })
        .unwrap();
    let v = |p: [i64; 3]| p.map(|i| Q::from_integer(i.into()));
    let req = TransverseProfileRequest {
        contour: "side".into(),
        profile: input.field("side").unwrap().clone(),
        sketch_feature: "lateral".into(),
        host_entry_face: "front".into(),
        entry_face_identity: f.lateral_entry_for_host_ordinal(face).unwrap(),
        frame: PocketFrame {
            origin: v([0, -25, 0]),
            x_axis: v([1, 0, 0]),
            y_axis: v([0, 0, 1]),
            normal: v([0, -1, 0]),
        },
        depth: Q::from_integer(depth.into()),
    };

    (input, f, req)
}
