//! The original common grid failed on the restricted network even after rounding.
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::NativeFeature,
};
#[test]
fn perforated_section_oblique_second_bend() {
    let plate = parse(include_str!(
        "../../docs/results/general-sweeps/plate.recipe.json"
    ))
    .unwrap();
    let section = plate.field("law").unwrap().field("section").unwrap();
    let recipe=parse(&format!(r#"{{"schema":"station_solid_v1","frame":null,"law":{{"kind":"sweep","section":{section},"steps":[
        {{"kind":"line","length":22}},{{"kind":"arc","normal":[-1,0],"radius":40,"half_tan":1}},
        {{"kind":"line","length":24}},{{"kind":"arc","normal":[0,-1],"radius":50,"half_tan":[404026225835,1000000000000]}},
        {{"kind":"line","length":26}}],"closed":false}}}}"#)).unwrap();
    let feature = NativeFeature::compile_station("two-bends".into(), recipe.clone()).unwrap();
    assert_eq!(
        feature
            .to_json()
            .field("section")
            .unwrap()
            .field("base")
            .unwrap(),
        &recipe
    );
    let report = feature.station_report().unwrap();
    assert_eq!(
        report.field("condition").unwrap().text().unwrap(),
        "certified"
    );
    assert_eq!(
        report.field("method").unwrap().text().unwrap(),
        "common_matrix_bernstein_box"
    );
    assert_eq!(
        report
            .field("segment_knots")
            .unwrap()
            .items()
            .unwrap()
            .len(),
        6
    );
    assert_eq!(
        report.field("analysis").unwrap(),
        &Json::String("deferred".into())
    );
    let before = feature.to_json();
    let step = feature.export_feature_step().unwrap();
    assert!(step.contains("MANIFOLD_SOLID_BREP"));
    assert_eq!(feature.to_json(), before);
}
