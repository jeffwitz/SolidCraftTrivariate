use solidcraft_trivariate::exact::bezier::Q;
use solidcraft_trivariate::json::parse;
use solidcraft_trivariate::section_patches::{
    closed_profile_from_spans, NativeFeature, PartitionChange, PocketFrame,
    TransverseProfileRequest,
};

fn filleted_stock() -> NativeFeature {
    let source = include_str!("../docs/reviews/compact-pocket-fillet-rails/native-feature.json");
    NativeFeature::from_json(&parse(source).unwrap()).unwrap()
}

fn request(feature: &NativeFeature) -> TransverseProfileRequest {
    let corners = [
        [-0.5, 1., 1.],
        [-1.5, 1., 1.],
        [-1.5, 2., 1.],
        [-0.5, 2., 1.],
    ];
    let spans: Vec<_> = (0..4)
        .map(|i| vec![corners[i], corners[(i + 1) % 4]])
        .collect();
    let body = feature.body();
    let face = body
        .split_edge_face_regions()
        .unwrap()
        .iter()
        .position(|&i| {
            let r = &body.boundary_regions[i];
            r.lineage.field("role").and_then(|v| v.text()) == Ok("lateral")
                && r.lineage.field("sketch_entity_id").and_then(|v| v.text()) == Ok("e3")
        })
        .unwrap();
    let vector = |a: [i64; 3]| a.map(|n| Q::from_integer(n.into()));
    TransverseProfileRequest {
        contour: "lateral-removal".into(),
        profile: closed_profile_from_spans(
            &spans,
            &["a", "b", "c", "d"].map(str::to_owned),
            "lateral-removal",
        )
        .unwrap(),
        sketch_feature: "side-sketch".into(),
        host_entry_face: "attached-to-left-wall".into(),
        entry_face_identity: feature.lateral_entry_for_host_ordinal(face).unwrap(),
        frame: PocketFrame {
            origin: vector([0, 0, 0]),
            x_axis: vector([0, -1, 0]),
            y_axis: vector([0, 0, 1]),
            normal: vector([-1, 0, 0]),
        },
        depth: Q::new(1.into(), 2.into()),
    }
}

#[test]
fn transverse_cut_replays_and_replaces_the_attached_profile() {
    let mut nominal = filleted_stock();
    let mut cut = request(&nominal);
    let edit = nominal.set_transverse_profile(cut.clone()).unwrap();
    assert_eq!(edit.edit.partition_change, PartitionChange::Repartitioned);
    let mut restored = NativeFeature::from_json(&nominal.to_json()).unwrap();
    assert_eq!(&restored.definition_body().unwrap(), restored.body());
    let by_tree = restored
        .with_design_lengths(restored.design_rows().unwrap().len() - 1, &[750_000])
        .unwrap();
    cut.depth = Q::new(3.into(), 4.into());
    restored.set_transverse_profile(cut.clone()).unwrap();
    let mut direct = filleted_stock();
    direct.set_transverse_profile(cut).unwrap();
    assert_eq!(by_tree.to_json(), direct.to_json());
    assert_eq!(restored.to_json(), direct.to_json());
    assert!(restored
        .body()
        .export_step_split_edges()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
}

#[test]
fn transverse_cut_refuses_stale_support_and_invalid_geometry_atomically() {
    let mut f = filleted_stock();
    let revision = f.revision();
    let mut unknown = request(&f);
    unknown.entry_face_identity = "missing-face".into();
    assert!(f.set_transverse_profile(unknown).is_err());
    let mut invalid = request(&f);
    invalid.frame.normal = invalid.frame.x_axis.clone();
    assert!(f.set_transverse_profile(invalid).is_err());
    assert_eq!(f.revision(), revision);
}

#[test]
fn intersecting_rectangular_cutter_keeps_the_filleted_pocket_revision() {
    // At y=5 and z=6 the original radius-2 cavity starts at x=3;
    // this lateral cutter reaches x=4 and straddles the floor z=5.5.
    let mut feature = filleted_stock();
    let revision = feature.revision();
    let mut cut = request(&feature);
    let loop_points = [
        [-4.5, 5., 1.],
        [-5.5, 5., 1.],
        [-5.5, 6., 1.],
        [-4.5, 6., 1.],
    ];
    let spans: Vec<_> = (0..4)
        .map(|k| vec![loop_points[k], loop_points[(k + 1) % 4]])
        .collect();
    cut.profile = closed_profile_from_spans(
        &spans,
        &["a", "b", "c", "d"].map(str::to_owned),
        &cut.contour,
    )
    .unwrap();
    cut.depth = Q::from_integer(3.into());
    assert!(feature.set_transverse_profile(cut.clone()).is_err());
    assert_eq!(feature.revision(), revision);
    cut.depth = Q::from_integer(4.into());
    feature.set_transverse_profile(cut).unwrap();
    let replay = NativeFeature::from_json(&feature.to_json()).unwrap();
    assert_eq!(replay.definition_body().unwrap(), *feature.body());
    feature.body().export_step_split_edges().unwrap();
}
