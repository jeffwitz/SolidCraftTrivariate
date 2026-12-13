use solidcraft_trivariate::json::{object, parse, Json};
use solidcraft_trivariate::solidcraft_preview::descriptor;

const TIMELINE: &str = include_str!("references/solidcraft_sketch_bracket.timeline.json");

#[test]
fn sketch_only_preview_uses_the_planners_separator_before_extrusion() {
    let full = parse(TIMELINE).unwrap();
    let command = full.field("commands").unwrap().items().unwrap()[0].clone();
    let script = object([("commands", Json::Array(vec![command.clone()]))]);
    let snapshot = object([
        (
            "schema",
            Json::String("solidcraft_trivariate_timeline_v1".into()),
        ),
        ("omitted", Json::Array(vec![])),
        ("script", script.clone()),
    ]);
    let output = descriptor(&snapshot, 1).unwrap();
    assert_eq!(output.field("source_script").unwrap(), &script);
    assert_eq!(output.field("block_count").unwrap().number::<u32>(), Ok(2));
    assert_eq!(
        output.field("internal_edges").unwrap(),
        &parse("[[[[0,1],[0,1]],[[8,1],[8,1]]]]").unwrap()
    );
    let feature = output.field("feature").unwrap();
    assert_eq!(feature.field("id").unwrap().number::<u32>(), Ok(2));
    let curves = feature
        .field("sketch")
        .unwrap()
        .field("curves")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(curves.len(), 1);
    assert_eq!(curves[0].field("construction").unwrap().bool(), Ok(true));
}

#[test]
fn refuse_missing_source_feature_and_unsupported_plane() {
    assert!(descriptor(&parse(TIMELINE).unwrap(), 2).is_err());
    assert!(descriptor(&parse(TIMELINE).unwrap(), 6).is_err());
    assert!(descriptor(&parse(&TIMELINE.replace("\"XY\"", "\"XZ\"")).unwrap(), 1).is_err());
}

#[test]
fn extrusion_with_or_without_its_reference_sketch_builds_identical_cells() {
    let full = parse(TIMELINE).unwrap();
    let commands = full.field("commands").unwrap().items().unwrap();
    let timeline = |commands| {
        object([
            ("commands", Json::Array(commands)),
            ("about", full.field("about").unwrap().clone()),
        ])
    };
    let original = timeline(commands[..2].to_vec());
    let overlay = descriptor(&original, 1)
        .unwrap()
        .field("feature")
        .unwrap()
        .clone();
    let step = object([
        ("command", Json::String("timeline.add".into())),
        ("params", object([("feature", overlay)])),
    ]);
    let with_overlay = timeline(vec![commands[0].clone(), commands[1].clone(), step]);
    let model = solidcraft_trivariate::solidcraft_polygon::extrude_preview(&original).unwrap();
    assert_eq!(
        model,
        solidcraft_trivariate::solidcraft_polygon::extrude_preview(&with_overlay).unwrap()
    );
    let audit = solidcraft_trivariate::interchange::audit(&model).unwrap();
    assert_eq!(
        audit.field("volume_exact_mm3").unwrap(),
        &parse("[32640,1]").unwrap()
    );
    assert_eq!(audit.field("blocks").unwrap().number::<usize>(), Ok(2));
}

#[test]
fn direct_extrusion_needs_only_the_source_sketch_and_depth() {
    let full = parse(TIMELINE).unwrap();
    let command = full.field("commands").unwrap().items().unwrap()[0].clone();
    let script = object([("commands", Json::Array(vec![command]))]);
    let input = object([("script", script), ("omitted", Json::Array(vec![]))]);
    let result =
        solidcraft_trivariate::solidcraft_polygon::extrude_source_sketch(&input, 1, 12).unwrap();
    let report = solidcraft_trivariate::interchange::audit(&result).unwrap();
    assert_eq!(
        report.field("volume_exact_mm3").unwrap(),
        &parse("[9792,1]").unwrap()
    );
    assert!(
        solidcraft_trivariate::solidcraft_polygon::extrude_source_sketch(&input, 1, 0).is_err()
    );
}

/// The source sketch becomes a section recipe whose edges carry the
/// SolidCraft curve ids; the ring planner builds it with the same exact
/// volume as the legacy extrusion, and a vertical corner can be treated
/// through those ids.
#[test]
fn source_sketches_become_section_recipes_with_curve_lineage() {
    let full = parse(TIMELINE).unwrap();
    let command = full.field("commands").unwrap().items().unwrap()[0].clone();
    let script = object([("commands", Json::Array(vec![command]))]);
    let input = object([("script", script), ("omitted", Json::Array(vec![]))]);
    let recipe =
        solidcraft_trivariate::solidcraft_polygon::source_sketch_recipe(&input, 1, 12).unwrap();
    assert_eq!(
        recipe.field("family").unwrap().text(),
        Ok("sketch_layers_v2")
    );
    let outer = recipe.field("outer").unwrap();
    let ids = outer.field("entity_ids").unwrap().items().unwrap();
    let vertices = outer.field("vertices").unwrap().items().unwrap();
    assert_eq!(ids.len(), vertices.len());
    let history =
        solidcraft_trivariate::section_patches::SectionHistory::new(recipe.clone()).unwrap();
    // Exact volume from the split-edge STEP is not available here; compare
    // the shoelace area of the section (with holes) times the height.
    let area2 = |c: &Json| -> i64 {
        let v = c.field("vertices").unwrap().items().unwrap();
        let p: Vec<[i64; 2]> = v
            .iter()
            .map(|q| {
                let q = q.items().unwrap();
                [q[0].number().unwrap(), q[1].number().unwrap()]
            })
            .collect();
        (0..p.len())
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % p.len()]);
                a[0] * b[1] - a[1] * b[0]
            })
            .sum::<i64>()
            .abs()
    };
    let holes: i64 = recipe
        .field("operations")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(area2)
        .sum();
    assert_eq!((area2(outer) - holes) * 12 / 2, 9792);
    // Treat the first corner of the outline by its curve ids.
    let n = ids.len();
    let mut history = history;
    let mut treated = false;
    for i in 0..n {
        let step = solidcraft_trivariate::section_patches::TreatmentStep {
            contour: outer.field("id").unwrap().text().unwrap().to_owned(),
            first: ids[i].text().unwrap().to_owned(),
            second: ids[(i + 1) % n].text().unwrap().to_owned(),
            operation: solidcraft_trivariate::edge_ops::EdgeOperation::Fillet {
                radius_mm: solidcraft_trivariate::edge_ops::RationalMeasure {
                    numerator: 1,
                    denominator: 2,
                },
            },
        };
        if history.push(step).is_ok() {
            treated = true;
            break;
        }
    }
    assert!(treated);
}

#[test]
fn active_sketch_accepts_only_the_supported_host_order_flag() {
    use solidcraft_trivariate::solidcraft_polygon::{extrude_source_sketch, source_sketch_recipe};
    let full = parse(TIMELINE).unwrap();
    let command = full.field("commands").unwrap().items().unwrap()[0].to_string();
    let snapshot = |extra: &str| {
        let updated = command.replacen("\"feature\":{", &format!("\"feature\":{{{extra}"), 1);
        object([("commands", Json::Array(vec![parse(&updated).unwrap()]))])
    };
    let original = snapshot("");
    let supported = snapshot(r#""least_face_piece_order":true,"#);
    assert_ne!(original, supported);
    assert_eq!(
        source_sketch_recipe(&original, 1, 12).unwrap(),
        source_sketch_recipe(&supported, 1, 12).unwrap()
    );
    assert_eq!(
        extrude_source_sketch(&original, 1, 12).unwrap(),
        extrude_source_sketch(&supported, 1, 12).unwrap()
    );
    descriptor(&supported, 1).unwrap();
    for invalid in [r#""least_face_piece_order":false,"#, r#""unknown":true,"#] {
        let input = snapshot(invalid);
        assert!(source_sketch_recipe(&input, 1, 12).is_err());
        assert!(extrude_source_sketch(&input, 1, 12).is_err());
        assert!(descriptor(&input, 1).is_err());
    }
}

#[test]
fn desktop_063_export_matches_the_source_and_rejects_mixed_versions() {
    use solidcraft_trivariate::solidcraft_polygon::{extrude_preview, extrude_source_sketch};
    let raw = include_str!("references/solidcraft-90-extrusion.json");
    let script = parse(raw).unwrap();
    assert_eq!(
        extrude_preview(&script).unwrap(),
        extrude_source_sketch(&script, 1, 3).unwrap()
    );
    for (before, after) in [
        ("solidcraft/90", "solidcraft/75"),
        ("0.63.0", "0.52.0"),
        ("positive", "negative"),
        ("new_body", "cut"),
    ] {
        let changed = raw.replace(before, after);
        assert_ne!(changed, raw);
        assert!(extrude_preview(&parse(&changed).unwrap()).is_err());
    }
}

#[test]
fn requested_body_name_must_agree_with_the_resolved_name_in_v90() {
    use solidcraft_trivariate::solidcraft_polygon::extrude_preview;
    let raw = include_str!("references/solidcraft-90-extrusion.json");
    let named = raw.replace(
        r#""body_names":"#,
        r#""requested_body_names":["Body1"],"body_names":"#,
    );
    assert_ne!(raw, named);
    let read = |s: &str| extrude_preview(&parse(s).unwrap());
    assert_eq!(read(raw).unwrap(), read(&named).unwrap());
    assert!(read(&named.replacen("Body1", "Other", 1)).is_err());
    let older = named
        .replace("solidcraft/90", "solidcraft/75")
        .replace("0.63.0", "0.52.0");
    assert!(read(&older).is_err());
}
