//! Public native API: one accepted revision, no tentative edits on failure.
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::{parse, Json},
    nurbs_body::NurbsBody,
    section_patches::NativeFeature,
};

fn plate() -> Json {
    parse(include_str!(
        "references/embedded_perforated_plate.recipe.json"
    ))
    .unwrap()
}

fn floor(mut recipe: Json, z: &str) -> Json {
    let Json::Object(base) = &mut recipe else {
        unreachable!()
    };
    let height = base["height_mm"].clone();
    let Json::Array(cuts) = base.get_mut("operations").unwrap() else {
        unreachable!()
    };
    let Json::Object(cut) = &mut cuts[0] else {
        unreachable!()
    };
    cut.insert(
        "z_interval_mm".into(),
        Json::Array(vec![Json::Number(z.into()), height]),
    );
    recipe
}

#[test]
fn compiled_replacement_and_atomic_failure() {
    let mut feature = NativeFeature::compile_sweep("identity".into(), plate()).unwrap();
    let original = feature.revision();
    let reopened = NativeFeature::from_json(&parse(&original.0).unwrap()).unwrap();
    assert_eq!(feature.body(), reopened.body());
    assert_eq!(feature.definition_body().unwrap(), *feature.body());
    assert_eq!(feature.section().body().unwrap(), *feature.body());
    assert_eq!(
        NurbsBody::from_json(&feature.body().to_json()).unwrap(),
        *feature.body()
    );
    let structure = feature.body().validate_structure().unwrap();
    assert!(structure.spans > structure.parents);
    let view = feature.sweep_view(structure.spans).unwrap().unwrap();
    assert_eq!(view.columns.len(), structure.parents);
    assert!(feature.sweep_view(structure.spans - 1).unwrap().is_err());
    assert!(feature.recompile_sweep(floor(plate(), "-1")).is_err());
    let radius = RationalMeasure {
        numerator: 1,
        denominator: 2,
    };
    assert!(feature
        .cap_edit("bore", true, EdgeOperation::Fillet { radius_mm: radius })
        .is_err());
    assert_eq!(feature.revision(), original);
    feature.recompile_sweep(floor(plate(), "5.25")).unwrap();
    assert_eq!(feature.uuid(), reopened.uuid());
    assert_ne!(feature.revision(), original);
    assert_eq!(reopened.revision(), original);
    assert!(feature.body().boundary_regions.iter().any(|r| r
        .lineage
        .field("role")
        .unwrap()
        .text()
        == Ok("pocket_floor")));
    feature.recompile_sweep(plate()).unwrap();
    assert_eq!(feature.revision(), original);
}

#[test]
fn protected_core_is_transactional_across_floor_and_rim_replay() {
    let mut recipe = plate();
    let Json::Object(base) = &mut recipe else {
        unreachable!()
    };
    let Json::Array(cuts) = base.get_mut("operations").unwrap() else {
        unreachable!()
    };
    let cut = cuts.pop().unwrap();
    let mut f = NativeFeature::compile_sweep("identity".into(), recipe).unwrap();
    let stock = f.revision();
    assert!(f.insert_sweep_cavity(Json::Null).is_err());
    assert_eq!(f.revision(), stock);
    f.insert_sweep_cavity(cut.clone()).unwrap();
    let through = f.revision();
    let global = NativeFeature::compile_sweep("identity".into(), plate()).unwrap();
    assert_ne!(f.section(), global.section());
    assert!(f.sweep_view(4096).unwrap().is_err());
    assert!(f.rim_spans(1).unwrap().is_err());
    assert!(f.insert_sweep_cavity(cut).is_err());
    assert!(f.recompile_sweep(floor(plate(), "12")).is_err());
    assert!(f.remove_sweep_cavity("other").is_err());
    assert_eq!(f.revision(), through);
    let mm = RationalMeasure {
        numerator: 1,
        denominator: 2,
    };
    f.set_sweep_rim(
        "bore",
        Some(EdgeOperation::Chamfer {
            setback_first_mm: mm,
            setback_second_mm: mm,
        }),
    )
    .unwrap();
    let bevel = f.revision();
    assert!(f.remove_sweep_cavity("bore").is_err());
    assert_eq!(f.revision(), bevel);
    f.recompile_sweep(floor(plate(), "2.5")).unwrap();
    let blind = f.revision();
    assert_ne!(blind, bevel);
    assert!(f
        .body()
        .boundary_regions
        .iter()
        .any(|b| b.feature == "feature/bore/lower"));
    assert!(f
        .body()
        .boundary_regions
        .iter()
        .any(|b| b.feature == "feature/bore/upper_rim"));
    f.recompile_sweep(plate()).unwrap();
    assert_eq!(f.revision(), bevel);
    f.set_sweep_rim("bore", None).unwrap();
    assert_eq!(f.revision(), through);
    f.remove_sweep_cavity("bore").unwrap();
    assert_eq!(f.revision(), stock);
    for state in [through, bevel, blind, stock] {
        let copy = NativeFeature::from_json(&parse(&state.0).unwrap()).unwrap();
        assert_eq!(copy.revision(), state);
        assert_eq!(&copy.definition_body().unwrap(), copy.body());
    }
}
