//! Exact or declared contacts must survive ordinary timeline replay.
//! These exports use the original sketch indices, including helpers.
use super::{parse, Json};
use solidcraft_trivariate::section_patches::solidcraft_columns::{Construction, GeometryReview};

const DOUBLE: &str = include_str!("../regressions/plane_partition/guided/link2equal.json");
const TRIPLE: &str = include_str!("../regressions/plane_partition/guided/link3flat.json");

fn field<'a>(input: &'a mut Json, key: &str) -> &'a mut Json {
    let Json::Object(obj) = input else {
        panic!("expected object")
    };
    obj.get_mut(key).unwrap()
}

fn items(input: &mut Json) -> &mut Vec<Json> {
    let Json::Array(v) = input else {
        panic!("expected array")
    };
    v
}

fn sketch(input: &mut Json) -> &mut Json {
    let command = &mut items(field(field(input, "script"), "commands"))[1];
    field(field(field(command, "params"), "feature"), "sketch")
}

fn contact_body(input: &Json, expected: usize) -> Json {
    let saved = input.clone();
    let result = Construction::plan(input)
        .unwrap()
        .review_geometry()
        .unwrap();
    let GeometryReview::Transition(v) = result else {
        panic!("missing transition proof")
    };
    assert_eq!(&saved, input);
    assert_eq!(v.declarations.len(), expected);
    assert_eq!(v.material_guides.len(), expected);
    for (d, g) in v.declarations.iter().zip(&v.material_guides) {
        assert_eq!((&d.line, &d.guide), (&g.line, &g.guide));
        assert!(g.line.starts_with(&format!("{}/", g.line_operation)));
        assert_ne!(g.disk_operation, g.line_operation);
        assert!(g.limit_mm2 > Default::default() && !g.disk_entities.is_empty());
        for id in &g.disk_entities {
            assert!(id.starts_with(&format!("{}/", g.disk_operation)));
        }
        let [a, b] = &g.segment_mm;
        let dx = &b[0] - &a[0];
        let dy = &b[1] - &a[1];
        let cross = &dx * (&g.center_mm[1] - &a[1]) - &dy * (&g.center_mm[0] - &a[0]);
        assert_eq!(cross.pow(2), &g.radius_mm2 * (dx.pow(2) + dy.pow(2)));
    }
    assert!(v.declarations.iter().all(|d| d.exact));
    assert!(v.changes.is_empty());
    assert_eq!(v.isolated.len(), 2 * expected);
    v.body.validate_structure().unwrap();
    v.body.validate_interface_orientation().unwrap();
    v.body.to_json()
}

#[test]
fn shared_guide_does_not_bow_adjacent_partial_separators() {
    // The old layout moved one end of a shared wall on one side only.
    let mut input = parse(DOUBLE).unwrap();
    let before = contact_body(&input, 4);
    let s = sketch(&mut input);
    let curves = items(field(s, "curves"));
    curves.insert(
        0,
        parse(r#"{"type":"line","a":1,"b":2,"id":"helper","construction":true}"#).unwrap(),
    );
    for c in items(field(s, "constraints")) {
        let a = c.field("a").unwrap().number::<usize>().unwrap();
        let b = c.field("b").unwrap().number::<usize>().unwrap();
        *field(c, "a") = Json::Number((b + 1).to_string());
        *field(c, "b") = Json::Number((a + 1).to_string());
    }
    items(field(s, "constraints")).reverse();
    assert_eq!(before, contact_body(&input, 4));
    contact_body(&parse(TRIPLE).unwrap(), 8);
}

#[test]
fn contradictory_or_missing_guides_refuse_before_a_body_is_returned() {
    for (n, reason) in [
        "missing tangent curve",
        "self tangent constraint",
        "declared tangency disagrees",
        "ambiguous tangent curve",
    ]
    .into_iter()
    .enumerate()
    {
        let mut input = parse(DOUBLE).unwrap();
        let s = sketch(&mut input);
        let constraints = items(field(s, "constraints"));
        match n {
            0 => *field(&mut constraints[0], "b") = Json::Number("999".into()),
            1 => *field(&mut constraints[0], "b") = Json::Number("0".into()),
            2 => *field(&mut items(field(s, "curves"))[4], "r") = Json::Number("25".into()),
            _ => {
                let v = items(field(s, "curves"));
                *field(&mut v[5], "id") = Json::String("l5".into());
            }
        }
        let saved = input.clone();
        let e = Construction::plan(&input)
            .unwrap()
            .review_geometry()
            .err()
            .expect("invalid contact");
        assert!(e.contains(reason), "{e:?} expected {reason}");
        assert_eq!(input, saved);
    }
}

#[test]
fn an_unresolved_temporary_grid_still_requires_exact_restored_spans() {
    use solidcraft_trivariate::section_patches::certify_vertex_spans;
    let input = parse(include_str!(
        "../regressions/plane_partition/guided/link2rational.json"
    ))
    .unwrap();
    let saved = input.clone();
    let GeometryReview::Transition(v) = Construction::plan(&input)
        .unwrap()
        .review_geometry()
        .unwrap()
    else {
        panic!("missing restored body")
    };
    assert_eq!(saved, input);
    assert_eq!(v.declarations.len(), 4);
    assert!(v.declarations.iter().all(|d| d.exact));
    assert_eq!(v.changes.len(), 4);
    assert_eq!(v.isolated.len(), 8);
    assert_eq!(
        certify_vertex_spans(&v.body).unwrap().len(),
        v.isolated.len()
    );
    v.body.validate_structure().unwrap();
    v.body.validate_interface_orientation().unwrap();
}

fn contour(input: &mut Json) -> &mut Json {
    let v = &mut items(field(field(input, "script"), "commands"))[0];
    field(field(field(v, "params"), "feature"), "sketch")
}

fn rail_body(raw: &Json, count: usize, bounded: bool) -> Json {
    use solidcraft_trivariate::section_patches::certify_contact_spans;
    let plan = Construction::plan(raw).unwrap();
    assert_eq!(plan.description().1.is_some(), bounded);
    let sketch = plan.sketch_joints().unwrap();
    let review = plan.review_geometry().unwrap();
    let evidence = review.contact_evidence(sketch);
    assert_eq!(evidence.items().unwrap().len(), count);
    for row in evidence.items().unwrap() {
        assert_eq!(row.field("closing").unwrap(), &Json::Bool(true));
        assert_eq!(row.field("exact").unwrap(), &Json::Bool(true));
    }
    let GeometryReview::Transition(v) = review else {
        panic!("missing closed interval evidence")
    };
    assert!(v.changes.is_empty() && v.isolated.is_empty());
    assert!(!v.rails.is_empty());
    assert_eq!(
        certify_contact_spans(&v.body).unwrap().rails.len(),
        v.rails.len()
    );
    v.body.validate_structure().unwrap();
    v.body.validate_interface_orientation().unwrap();
    v.body.to_json()
}

#[test]
fn closing_jets_retain_the_original_sketch_stations() {
    for (n, raw) in [
        (
            1,
            include_str!("../regressions/plane_partition/guided/rail_17.json"),
        ),
        (
            1,
            include_str!("../regressions/plane_partition/guided/biarc_17.json"),
        ),
        (
            2,
            include_str!("../regressions/plane_partition/guided/twins_17.json"),
        ),
    ] {
        let mut dto = parse(raw).unwrap();
        let initial = rail_body(&dto, n, true);
        let s = contour(&mut dto);
        items(field(s, "curves")).insert(
            0,
            parse(r#"{"type":"line","a":1,"b":2,"id":"helper","construction":true}"#).unwrap(),
        );
        for c in items(field(s, "constraints")) {
            let a = c.field("a").unwrap().number::<usize>().unwrap();
            let b = c.field("b").unwrap().number::<usize>().unwrap();
            *field(c, "a") = Json::Number((b + 1).to_string());
            *field(c, "b") = Json::Number((a + 1).to_string());
        }
        items(field(s, "constraints")).reverse();
        assert_eq!(initial, rail_body(&dto, n, true));
    }
}

#[test]
fn exact_geometry_can_establish_a_tangent_without_a_saved_constraint() {
    let mut raw = parse(include_str!(
        "../regressions/plane_partition/guided/rail_0.json"
    ))
    .unwrap();
    let expected = rail_body(&raw, 1, false);
    items(field(contour(&mut raw), "constraints")).clear();
    assert_eq!(expected, rail_body(&raw, 0, false));
}

#[test]
fn a_constraint_cannot_invent_a_missing_or_contradictory_contact() {
    for n in 0..4 {
        let mut dto = parse(include_str!(
            "../regressions/plane_partition/guided/rail_17.json"
        ))
        .unwrap();
        let sketch = contour(&mut dto);
        match n {
            0 => items(field(sketch, "constraints")).clear(),
            1 => {
                *field(&mut items(field(sketch, "constraints"))[0], "b") =
                    Json::Number("999".into())
            }
            2 => {
                let x = &mut items(field(&mut items(field(sketch, "points"))[4], "pos"))[1];
                *x = Json::Number("15".into());
            }
            _ => {
                let v = items(field(sketch, "curves"));
                *field(&mut v[1], "id") = Json::String("l1".into());
            }
        }
        let untouched = dto.clone();
        let result = Construction::plan(&dto).unwrap().review_geometry();
        assert!(result.is_err(), "invalid sketch {n} admitted");
        assert_eq!(dto, untouched);
    }
}

#[test]
fn a_saved_direction_can_be_rounded_independently_of_two_equal_radii() {
    fn input(drift: &str) -> Json {
        let mut dto = parse(include_str!(
            "../regressions/plane_partition/guided/rail_0.json"
        ))
        .unwrap();
        let far = &mut items(field(contour(&mut dto), "points"))[4];
        items(field(far, "pos"))[1] = Json::Number(drift.into());
        dto
    }

    for drift in ["0.000001", "-0.000001"] {
        let dto = input(drift);
        let saved = dto.clone();
        rail_body(&dto, 1, true);
        let result = Construction::plan(&dto)
            .unwrap()
            .analysis(|_, _, _, _| panic!("a closing contact must bypass ordinary host seams"))
            .unwrap();
        assert!(
            matches!(result, GeometryReview::Transition(v) if v.changes.is_empty() && !v.rails.is_empty())
        );
        assert_eq!(dto, saved);

        let mut silent = dto.clone();
        items(field(contour(&mut silent), "constraints")).clear();
        // Missing intent must not authorize any intervention on a circle
        // consistent with both endpoints.
        let plan = Construction::plan(&silent).unwrap();
        assert!(plan.description().1.is_none());
        assert!(plan.sketch_joints().unwrap().is_empty());
    }
    let contradictory = input("0.001");
    let untouched = contradictory.clone();
    assert!(Construction::plan(&contradictory)
        .unwrap()
        .review_geometry()
        .is_err());
    assert_eq!(untouched, contradictory);
}

#[test]
fn an_interior_guide_preserves_both_sides_of_the_height_step() {
    // The contact is in the middle of a finite line. Neither endpoint
    // should be selected, even when the guide precedes the line.
    let mut draw = parse(include_str!(
        "../regressions/plane_partition/guided/covered_station.json"
    ))
    .unwrap();
    let GeometryReview::Transition(v) = Construction::plan(&draw)
        .unwrap()
        .review_geometry()
        .unwrap()
    else {
        panic!("missing exact fallback")
    };
    assert!(v.declarations.is_empty() && v.changes.is_empty());
    assert!(v.material_guides.is_empty());
    assert_eq!(v.isolated.len(), 2);
    let no_hint = v.body.to_json();
    let sketch = contour(&mut draw);
    items(field(sketch, "points"))
        .push(parse(r#"{"fixed":false,"id":"padCenter","pos":[25,31]}"#).unwrap());
    items(field(sketch, "curves")).insert(
        0,
        parse(r#"{"id":"padGuide","type":"circle","construction":true,"c":13,"r":8}"#).unwrap(),
    );
    for pair in items(field(sketch, "constraints")) {
        for k in ["a", "b"] {
            let i = field(pair, k).number::<usize>().unwrap();
            *field(pair, k) = Json::Number((i + 1).to_string());
        }
    }
    items(field(sketch, "constraints"))
        .push(parse(r#"{"id":"joint","type":"tangent","a":0,"b":5}"#).unwrap());
    assert_eq!(contact_body(&draw, 1), no_hint);
    let s = contour(&mut draw);
    *field(&mut items(field(s, "curves"))[0], "r") = Json::Number("7".into());
    let saved = draw.clone();
    let reason = Construction::plan(&draw)
        .unwrap()
        .review_geometry()
        .err()
        .expect("stale interior tangent guide");
    assert!(reason.contains("declared tangency disagrees"), "{reason}");
    assert_eq!(draw, saved);
}

#[test]
fn a_rounded_interior_contact_exposes_its_own_radius_bound() {
    // All eight base joints have separate radial certificates. A change
    // of the post radius is neither a moving sketch point nor an exact guide.
    let input = parse(include_str!(
        "../regressions/plane_partition/guided/crest_17.json"
    ))
    .unwrap();
    let before = input.clone();
    let plan = Construction::plan(&input).unwrap();
    let joints = plan.sketch_joints().unwrap();
    assert_eq!(joints.len(), 8);
    let review = plan.review_geometry().unwrap();
    let records = review.contact_evidence(joints);
    let GeometryReview::Transition(v) = review else {
        panic!("missing covered support")
    };
    assert_eq!(v.isolated.len(), 2);
    assert!(v.changes.is_empty() && v.rails.is_empty());
    assert_eq!(v.maximum_movement_squared(), None);
    let [support] = v.declarations.as_slice() else {
        panic!("expected one disk guide")
    };
    let [resolved] = v.material_guides.as_slice() else {
        panic!("missing material disk")
    };
    assert_eq!(resolved.line_operation, "feature-2");
    assert_eq!(resolved.disk_operation, "feature-3");
    assert_eq!(
        resolved.center_mm.each_ref().map(|v| v.to_string()),
        ["231939/15625", "1847737/50000"]
    );
    assert_ne!(resolved.radius_mm2.to_string(), "64");
    assert!(!support.exact);
    let bound = support.radius_bound_mm.as_ref().unwrap();
    assert!(bound > &Default::default() && bound < v.profile_bound_mm.as_ref().unwrap());
    let receipt = records
        .items()
        .unwrap()
        .iter()
        .find(|r| r.field("guide").is_ok())
        .unwrap();
    assert_eq!(
        receipt.field("radius_bound_mm").unwrap().text().unwrap(),
        bound.to_string()
    );
    assert_eq!(receipt.field("line").unwrap().text().unwrap(), support.line);
    assert_eq!(
        receipt.field("guide").unwrap().text().unwrap(),
        support.guide
    );
    v.body.validate_structure().unwrap();
    v.body.validate_interface_orientation().unwrap();
    assert_eq!(input, before);
}

#[test]
fn a_transverse_trim_keeps_the_two_endpoint_radius_witnesses() {
    use num_rational::BigRational as Q;
    for raw in [
        include_str!("../regressions/plane_partition/guided/cut_fitted_arc.json"),
        include_str!("../regressions/plane_partition/guided/cut_fitted_right.json"),
    ] {
        let input = parse(raw).unwrap();
        let before = input.clone();
        let plan = Construction::plan(&input).unwrap();
        assert_eq!(plan.sketch_joints().unwrap().len(), 8);
        let GeometryReview::Primary(v, records) = plan.review_geometry().unwrap() else {
            panic!("a transverse trim needs no height transition");
        };
        let [contact] = records.as_slice() else {
            panic!("expected exactly one transverse crossing")
        };
        assert!(!contact.split_plane);
        let [lo, hi] = &contact.original_parameter;
        assert!(&Q::from_integer(0.into()) < lo && lo < hi && hi < &Q::from_integer(1.into()));
        assert!(contact.bound_mm2 > Q::from_integer(0.into()));
        let relative = solidcraft_trivariate::tolerance::COLUMN_RELATIVE;
        let epsilon = Q::new(relative.numerator.into(), relative.denominator.into());
        assert!(contact.bound_mm2 <= epsilon.pow(2) * &contact.local_mm2);
        // Both extreme stations, in drawing units, must be inside
        // the disclosed disk around the point on the fitted arc.
        let [a, b] = &contact.original_line;
        for t in [lo, hi] {
            let d2: Q = (0..2)
                .map(|k| (&a[k] + t * (&b[k] - &a[k]) - &contact.position[k]).pow(2))
                .sum();
            assert!(d2 <= contact.bound_mm2);
        }
        v.body.validate_structure().unwrap();
        v.body.validate_interface_orientation().unwrap();
        assert_eq!(input, before);
    }
}

#[test]
fn a_small_profile_error_cannot_pay_for_a_large_trim_drift() {
    let mut draw = parse(include_str!(
        "../regressions/plane_partition/guided/cut_fitted_arc.json"
    ))
    .unwrap();
    // Move the cutting edge close to tangency while keeping the
    // declared corner radii and joints byte-identical.
    let command = &mut items(field(field(&mut draw, "script"), "commands"))[2];
    let tool = field(field(field(command, "params"), "feature"), "sketch");
    let points = items(field(tool, "points"));
    *field(&mut points[2], "pos") = parse("[2.352690,24.558349]").unwrap();
    *field(&mut points[3], "pos") = parse("[-2.325257,39.859225]").unwrap();
    let before = draw.clone();
    let error = Construction::plan(&draw)
        .unwrap()
        .review_geometry()
        .err()
        .expect("amplified radial error");
    assert!(error.contains("exceeds its local joint budget"), "{error}");
    assert_eq!(draw, before);
}

#[test]
fn identify_the_two_material_flanks_before_attempting_interior_nets() {
    // The independently reduced row in crossing_tangent_webs.py already
    // needs a 152-bit denominator after these two tangents are placed.
    let input = parse(include_str!(
        "../counterexamples/crossing_tangent_webs.json"
    ))
    .unwrap();
    let saved = input.clone();
    let why = Construction::plan(&input)
        .unwrap()
        .review_geometry()
        .err()
        .expect("unrepresentable transverse corner");
    for part in [
        "mandatory turn",
        "feature-3/sketch-2/l3",
        "feature-6/sketch-5/l3",
        "section, signed 128-bit",
    ] {
        assert!(why.contains(part), "{why}");
    }
    assert_eq!(input, saved);
}
