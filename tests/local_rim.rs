//! Semantic native editing, atomic refusal and complete snapshot replay.
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::{parse, Json},
    section_patches::NativeFeature,
};

fn size(n: i64, d: i64) -> RationalMeasure {
    RationalMeasure {
        numerator: n.into(),
        denominator: d.into(),
    }
}
fn round(n: i64, d: i64) -> Option<EdgeOperation> {
    Some(EdgeOperation::Fillet {
        radius_mm: size(n, d),
    })
}
fn recipe(floor: &str) -> Json {
    let mut recipe = parse(include_str!(
        "references/embedded_perforated_plate.recipe.json"
    ))
    .unwrap();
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
        Json::Array(vec![Json::Number(floor.into()), height]),
    );
    recipe
}

#[test]
fn local_edit_and_snapshot_replay() {
    let mut f = NativeFeature::compile_sweep("identity".into(), recipe("0")).unwrap();
    let bare = f.revision();
    assert!(f.set_sweep_rim("rim", round(1, 1)).is_err());
    assert_eq!(f.revision(), bare);
    f.set_sweep_rim(
        "bore",
        Some(EdgeOperation::Chamfer {
            setback_first_mm: size(1, 1),
            setback_second_mm: size(3, 4),
        }),
    )
    .unwrap();
    let bevel = f.revision();
    assert!(f.sweep_view(4096).unwrap().is_err());
    assert!(f.rim_spans(1).unwrap().is_err());
    for (name, op) in [
        ("other", round(1, 1)),
        ("bore", round(0, 1)),
        ("bore", round(1, 0)),
        ("bore", round(3, 1)),
        ("other", None),
    ] {
        assert!(f.set_sweep_rim(name, op).is_err());
        assert_eq!(f.revision(), bevel);
    }
    f.set_sweep_rim("bore", round(1, 1)).unwrap();
    let rolled = f.revision();
    assert_ne!(rolled, bevel);
    let mut renamed = recipe("3");
    let Json::Object(base) = &mut renamed else {
        unreachable!()
    };
    let Json::Array(cuts) = base.get_mut("operations").unwrap() else {
        unreachable!()
    };
    let Json::Object(cut) = &mut cuts[0] else {
        unreachable!()
    };
    cut.insert("operation_id".into(), Json::String("unrelated".into()));
    assert!(f.recompile_sweep(renamed).is_err());
    assert_eq!(f.revision(), rolled);
    f.recompile_sweep(recipe("3")).unwrap();
    assert!(f
        .body()
        .boundary_regions
        .iter()
        .any(|r| r.feature == "feature/bore/lower"));
    assert!(f
        .body()
        .boundary_regions
        .iter()
        .any(|r| r.feature == "feature/bore/upper_rim"));
    f.recompile_sweep(recipe("0")).unwrap();
    assert_eq!(f.revision(), rolled);
    f.set_sweep_rim("bore", None).unwrap();
    assert_eq!(f.revision(), bare);
    for v in [bevel, rolled, bare] {
        let restored = NativeFeature::from_json(&parse(&v.0).unwrap()).unwrap();
        assert_eq!(restored.uuid(), f.uuid());
        assert_eq!(restored.revision(), v);
        assert_eq!(&restored.definition_body().unwrap(), restored.body());
    }
}

#[test]
fn a_design_selection_survives_thickness_and_sketch_changes() {
    let mut f = NativeFeature::compile_sweep("identity".into(), recipe("0")).unwrap();
    f.set_sweep_rim("bore", round(1, 1)).unwrap();
    let before = f.revision();
    let Json::Object(mut p) = recipe("3") else {
        unreachable!()
    };
    let Json::Array(cuts) = p.get_mut("operations").unwrap() else {
        unreachable!()
    };
    let Json::Object(cut) = &mut cuts[0] else {
        unreachable!()
    };
    let Json::Array(curves) = cut.get_mut("nurbs_entities").unwrap() else {
        unreachable!()
    };
    let Json::Object(curve) = &mut curves[0] else {
        unreachable!()
    };
    let Json::Array(controls) = curve.get_mut("controls").unwrap() else {
        unreachable!()
    };
    for pt in controls {
        let Json::Array(h) = pt else { unreachable!() };
        let number = |v: &Json| v.to_string().parse::<i64>().unwrap();
        let centre = 20 * number(&h[2]);
        for c in &mut h[..2] {
            let radial = number(c) - centre;
            assert_eq!(radial % 5, 0);
            *c = Json::Number((centre + 6 * radial / 5).to_string());
        }
    }
    f.recompile_sweep(Json::Object(p)).unwrap();
    let after = f.revision();
    assert_ne!(before, after);
    for (name, op) in [
        ("start", "stock-op"),
        ("end", "stock-op"),
        ("feature/bore/wall", "bore-op"),
        ("feature/bore/lower", "bore-op"),
        ("feature/bore/upper_rim", "feature/bore/upper_rim"),
    ] {
        let mut count = 0;
        for face in &f.body().boundary_regions {
            if face.feature != name {
                continue;
            }
            count += 1;
            assert_eq!(
                face.lineage.field("operation_id").unwrap().text().unwrap(),
                op
            );
            if name.ends_with("wall") || name.ends_with("rim") {
                assert_eq!(
                    face.lineage
                        .field("sketch_entity_id")
                        .unwrap()
                        .text()
                        .unwrap(),
                    "bore-curve"
                );
            }
        }
        assert!(count > 0);
    }
    // Native snapshot undo + redo. Host UI transactions are a separate gate.
    for v in [before, after] {
        f = NativeFeature::from_json(&parse(&v.0).unwrap()).unwrap();
        assert_eq!(f.revision(), v);
    }
}
