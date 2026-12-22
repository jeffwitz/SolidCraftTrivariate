//! The body digest alone cannot bind a cached wall to a different edit.
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::parse,
    section_patches::NativeFeature,
};

#[test]
fn cached_wall_cannot_be_claimed_by_an_unrelated_operation_or_entity() {
    let mut f = super::stock(0, 0, 1, 0, false);
    f.through_cut(super::hole("primary", 0, 0, 4)).unwrap();
    let (text, _) = f.revision();
    let copy = NativeFeature::from_json(&parse(&text).unwrap()).unwrap();
    assert_eq!(copy.revision(), f.revision());
    for id in ["cut-primary", "edge-primary"] {
        let mut bad = parse(&text).unwrap();
        let solidcraft_trivariate::json::Json::Object(fields) = &mut bad else {
            unreachable!()
        };
        let edits = fields.get_mut("edits").unwrap();
        let changed = edits
            .to_string()
            .replace(&format!("\"{id}\""), "\"wrong-source\"");
        assert_ne!(changed, edits.to_string());
        *edits = parse(&changed).unwrap();
        assert_eq!(bad.field("body"), f.to_json().field("body"));
        assert!(
            NativeFeature::from_json(&bad).is_err(),
            "accepted a different {id}"
        );
    }
}

#[test]
fn an_identical_circle_with_a_new_entity_is_not_the_selected_source() {
    let original = include_str!("../references/embedded_perforated_plate.recipe.json");
    let renamed = parse(&original.replace("bore-curve", "other-curve")).unwrap();
    let mut f = NativeFeature::compile_sweep("identity".into(), parse(original).unwrap()).unwrap();
    f.set_sweep_rim(
        "bore",
        Some(EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: 1,
                denominator: 1,
            },
        }),
    )
    .unwrap();
    let before = f.revision();
    assert!(f.recompile_sweep(renamed).is_err());
    assert_eq!(f.revision(), before);
}
