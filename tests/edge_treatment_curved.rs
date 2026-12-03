//! Public curved-edge construction tests. Analytic references are independent
//! of the constructor; stored maps are integrated without the kernel evaluator.

use solidcraft_trivariate::{
    complex_audit::audit_native_model,
    edge_ops::{
        treat_edges, CertificateStatus, ConstructionAccuracy, ConstructionReport, EdgeOperation,
        EdgeTreatmentOutcome, EdgeTreatmentRequest, RationalMeasure, RefusalCode, RegularityMode,
    },
    edge_treatment_complex::{audited_operand_geometry, export_audited_operand_step},
    interchange,
    json::{self, Json},
};

#[path = "references/curved_rim_boundary.rs"]
mod boundary_oracle;
#[path = "references/curved_rim_cases.rs"]
mod cases;
#[path = "references/multiblock_volume.rs"]
mod volume_oracle;

const SIZE: RationalMeasure = RationalMeasure {
    numerator: 1,
    denominator: 8,
};

fn plate() -> cases::CircleCase {
    cases::CircleCase {
        width: 40,
        depth: 40,
        height: 12,
        radius: 5,
        center: [20, 20],
        rotation: 0,
        translation: [0; 3],
        scale_numerator: 1,
        scale_denominator: 1,
        upper: true,
        fillet: true,
    }
}

fn accepted(request: EdgeTreatmentRequest) -> (Json, ConstructionReport) {
    match treat_edges(request) {
        EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!("curved rim refused as {code:?}: {}", details.explanation)
        }
    }
}

fn number(value: RationalMeasure) -> f64 {
    value.numerator as f64 / value.denominator as f64
}

fn check_geometry(model: &Json, report: &ConstructionReport) {
    eprintln!("curved rim: structural and stored-map audit");
    let audit = audit_native_model(model).expect("exact incidence and closed shell must pass");
    assert_eq!(audit.boundary_components, 1);
    assert!(!audit.incidence.interfaces.is_empty());
    assert_eq!(report.chains.len(), 1);
    let chain = &report.chains[0];
    assert!(!chain.affected_blocks.is_empty());
    assert!(!chain.certificates.is_empty());
    assert!(chain
        .certificates
        .iter()
        .all(|certificate| certificate.status == CertificateStatus::Valid));
    assert_eq!(chain.regularity, RegularityMode::Geometric);
    assert_eq!(chain.accuracy, ConstructionAccuracy::Exact);
    eprintln!("curved rim: exact history replay");
    audited_operand_geometry(model).expect("the stored construction must replay exactly");
    eprintln!("curved rim: geometry and replay passed");
}

fn check_volume(
    case: cases::CircleCase,
    source: &Json,
    model: &Json,
    report: &ConstructionReport,
    size: RationalMeasure,
) {
    eprintln!("curved rim: independent stored-map volume and section equations");
    let (volume, minimum) = volume_oracle::integrate(model, 24);
    assert!(
        minimum > 0.0,
        "interior diagnostic found a reversed map: {minimum}"
    );
    let expected_removed = cases::removed_circle_volume(
        case.fillet,
        case.radius as f64 * case.scale(),
        number(size) * case.scale(),
        true,
    );
    let tolerance = 2e-8 * case.scale().powi(3);
    let before = volume_oracle::integrate(source, 24).0;
    assert!((before - case.source_volume()).abs() < tolerance);
    assert!(
        (volume - (case.source_volume() - expected_removed)).abs() < tolerance,
        "stored volume {volume}, analytic {}, tolerance {tolerance}, {case:?}",
        case.source_volume() - expected_removed
    );
    check_report_interval(report, volume - before, tolerance);
    boundary_oracle::check_circle(
        model,
        |point| case.unplace(point),
        case.center.map(|value| value as f64),
        case.radius as f64,
        case.height as f64,
        number(size),
        case.upper,
        case.fillet,
        true,
    );
}

fn check_report_interval(report: &ConstructionReport, measured_change: f64, numerical_error: f64) {
    let chain = &report.chains[0];
    let error = chain
        .signed_volume_error_bound_mm3
        .map(number)
        .unwrap_or(0.0);
    assert!((number(chain.signed_volume_change_mm3) - measured_change).abs() <= error + numerical_error,
        "reported interval misses the independent stored-map volume change {measured_change}: {chain:?}");
}

fn altered_pole(mut model: Json) -> Json {
    let Json::Object(fields) = &mut model else {
        unreachable!()
    };
    let Json::Array(blocks) = fields.get_mut("blocks").unwrap() else {
        unreachable!()
    };
    let Json::Object(block) = blocks.last_mut().unwrap() else {
        unreachable!()
    };
    let Json::Array(controls) = block.get_mut("controls").unwrap() else {
        unreachable!()
    };
    let Json::Array(point) = controls.last_mut().unwrap() else {
        unreachable!()
    };
    point[0] = Json::Number((point[0].number::<i64>().unwrap() + 1).to_string());
    model
}

#[test]
fn circular_bore_rims_on_both_caps_accept_native_fillets_and_chamfers() {
    let size = RationalMeasure {
        numerator: 1,
        denominator: 4,
    };
    for upper in [false, true] {
        for fillet in [false, true] {
            let case = cases::CircleCase {
                upper,
                fillet,
                ..plate()
            };
            let source = interchange::build(&case.recipe("named-plate")).unwrap();
            let before = source.to_string();
            eprintln!("named circle: construct, upper={upper}, fillet={fillet}");
            let (treated, report) = accepted(case.request(source.clone(), "named-plate", size));
            eprintln!("named circle: construction accepted");
            assert_eq!(source.to_string(), before);
            check_geometry(&treated, &report);
            check_volume(case, &source, &treated, &report, size);
            let q24 = volume_oracle::integrate(&treated, 24).0;
            let q32 = volume_oracle::integrate(&treated, 32).0;
            assert!(
                (q24 - q32).abs() < 2e-8,
                "the independent quadrature is not resolved"
            );
            eprintln!("named circle: STEP export and tamper rejection");
            let step = export_audited_operand_step(&treated).expect("native treated shell exports");
            assert!(step.contains("CLOSED_SHELL") && step.contains("MANIFOLD_SOLID_BREP"));
            assert!(audited_operand_geometry(&altered_pole(treated.clone())).is_err());
            eprintln!("named circle: all checks passed, upper={upper}, fillet={fillet}");
            if let Some(directory) = std::env::var_os("CURVED_RIM_EXPORT_DIR") {
                let directory = std::path::PathBuf::from(directory);
                std::fs::create_dir_all(&directory).unwrap();
                let name = format!(
                    "bore-{}-{}",
                    if upper { "upper" } else { "lower" },
                    if fillet { "fillet" } else { "chamfer" }
                );
                std::fs::write(directory.join(format!("{name}.json")), treated.to_string())
                    .unwrap();
                std::fs::write(directory.join(format!("{name}.step")), step).unwrap();
            }
        }
    }
}

#[test]
fn seeded_curved_rim_corpus_preserves_geometry_across_poses_and_scales() {
    let generated = cases::seeded_cases();
    assert_eq!(generated.len(), 50);
    for (index, case) in generated.into_iter().enumerate() {
        let id = format!("generated-{index}");
        let source = interchange::build(&case.recipe(&id))
            .unwrap_or_else(|error| panic!("source {index}, {case:?}: {error}"));
        eprintln!("curved-rim case {index}: {case:?}");
        let (treated, report) = accepted(case.request(source.clone(), &id, SIZE));
        check_geometry(&treated, &report);
        check_volume(case, &source, &treated, &report, SIZE);
    }
}

#[test]
fn closed_rim_sources_have_audited_multispan_semantics() {
    for (index, case) in cases::seeded_cases().into_iter().enumerate() {
        let id = format!("generated-{index}");
        let source = interchange::build(&case.recipe(&id))
            .unwrap_or_else(|error| panic!("source {index}: {error}"));
        let selected = case.request(source, &id, SIZE);
        assert_eq!(
            audit_native_model(&selected.operand)
                .unwrap()
                .boundary_components,
            1
        );
    }
}

#[test]
fn curved_rim_refusals_leave_the_complete_operand_unchanged() {
    let case = plate();
    let source = interchange::build(&case.recipe("refusals")).unwrap();
    let request = case.request(source.clone(), "refusals", SIZE);
    let mut analysis = request.clone();
    analysis.regularity = RegularityMode::Analysis;
    let mut oversized = request.clone();
    oversized.operation = EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: 100,
            denominator: 1,
        },
    };
    for (selected, expected) in [
        (analysis, RefusalCode::AnalysisModeUnavailable),
        (oversized, RefusalCode::SizeExceedsLocalLimit),
    ] {
        match treat_edges(selected) {
            EdgeTreatmentOutcome::Refused {
                code,
                previous_model,
                ..
            } => {
                assert_eq!(code, expected);
                assert_eq!(previous_model.to_string(), source.to_string());
            }
            EdgeTreatmentOutcome::Accepted { .. } => {
                panic!("an unqualified curved-rim request was accepted")
            }
        }
    }
}

#[test]
fn both_rims_of_one_bore_keep_the_first_treatment_through_replay() {
    let first = cases::CircleCase {
        upper: true,
        fillet: true,
        ..plate()
    };
    let source = interchange::build(&first.recipe("both-caps")).unwrap();
    let (once, _) = accepted(first.request(source, "both-caps", SIZE));
    let second = cases::CircleCase {
        upper: false,
        fillet: false,
        ..first
    };
    let second_size = RationalMeasure {
        numerator: 1,
        denominator: 16,
    };
    let (twice, report) = accepted(second.request(once.clone(), "both-caps", second_size));
    check_geometry(&twice, &report);
    let removed = cases::removed_circle_volume(true, 5.0, number(SIZE), true)
        + cases::removed_circle_volume(false, 5.0, number(second_size), true);
    assert!(
        (volume_oracle::integrate(&twice, 24).0 - (first.source_volume() - removed)).abs() < 2e-8
    );
    check_report_interval(
        &report,
        volume_oracle::integrate(&twice, 24).0 - volume_oracle::integrate(&once, 24).0,
        2e-8,
    );
    assert_eq!(
        twice
            .field("solidcraft_operand")
            .unwrap()
            .field("operations")
            .unwrap()
            .items()
            .unwrap()
            .len(),
        2
    );
    assert!(audited_operand_geometry(&altered_pole(twice)).is_err());
}

#[test]
fn outer_nurbs_circle_rim_uses_the_opposite_curvature_correction() {
    let entity = cases::circle_entity("outer-circle", [7, -3], [5, 5]);
    let recipe = json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"outer-op","outer":{{"id":"outline","nurbs_entities":[{entity}]}},"operations":[],"height_mm":8}}"#)).unwrap();
    let source = interchange::build(&recipe).unwrap();
    let source_volume = volume_oracle::integrate(&source, 24).0;
    let cylinder_volume = std::f64::consts::PI * 25.0 * 8.0;
    assert!((source_volume - cylinder_volume).abs() < 2e-8);
    for fillet in [false, true] {
        let (treated, report) = accepted(cases::rim_request(
            source.clone(),
            "outer-op",
            "outer-circle",
            true,
            cases::operation(fillet, SIZE),
        ));
        check_geometry(&treated, &report);
        let expected =
            cylinder_volume - cases::removed_circle_volume(fillet, 5.0, number(SIZE), false);
        assert!((volume_oracle::integrate(&treated, 24).0 - expected).abs() < 2e-8);
        check_report_interval(
            &report,
            volume_oracle::integrate(&treated, 24).0 - source_volume,
            2e-8,
        );
        boundary_oracle::check_circle(
            &treated,
            |point| point,
            [7.0, -3.0],
            5.0,
            8.0,
            number(SIZE),
            true,
            fillet,
            false,
        );
    }
}

fn ph_bore_recipe() -> Json {
    let entity = cases::ph_loop_entity("ph-curve", [20, 12], 2);
    json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"ph-stock","outer":{{"id":"outline","vertices":[[0,0],[40,0],[40,40],[0,40]],"entity_ids":["a","b","c","d"]}},"operations":[{{"id":"ph-bore","operation_id":"ph-cut","operation":"remove","z_interval_mm":[0,12],"nurbs_entities":[{entity}]}}],"height_mm":12}}"#)).unwrap()
}

#[test]
fn noncircular_ph_source_has_an_independent_polynomial_area_oracle() {
    let source = interchange::build(&ph_bore_recipe()).expect("exact cubic PH loop builds");
    let expected = (40.0 * 40.0 - 101.0 / 5.0 * 4.0) * 12.0;
    let actual = volume_oracle::integrate(&source, 24).0;
    assert!(
        (actual - expected).abs() < 2e-8,
        "source area: {actual} vs {expected}"
    );
    let selected = cases::rim_request(
        source,
        "ph-cut",
        "ph-curve",
        true,
        cases::operation(true, SIZE),
    );
    assert_eq!(
        audit_native_model(&selected.operand)
            .unwrap()
            .boundary_components,
        1
    );
}

#[test]
fn noncircular_ph_nurbs_rim_uses_its_true_perimeter_and_curvature() {
    let source = interchange::build(&ph_bore_recipe()).unwrap();
    let source_volume = (40.0 * 40.0 - 101.0 / 5.0 * 4.0) * 12.0;
    for fillet in [false, true] {
        eprintln!("noncircular PH: construct, fillet={fillet}");
        let selected = cases::rim_request(
            source.clone(),
            "ph-cut",
            "ph-curve",
            true,
            cases::operation(fillet, SIZE),
        );
        let (treated, report) = accepted(selected);
        eprintln!("noncircular PH: construction accepted");
        check_geometry(&treated, &report);
        let expected_removed = cases::removed_closed_curve_volume(fillet, 32.0, number(SIZE), true);
        let (measured, minimum) = volume_oracle::integrate(&treated, 24);
        assert!(minimum > 0.0);
        assert!(
            (measured - (source_volume - expected_removed)).abs() < 2e-8,
            "noncircular stored volume {measured}, expected {}",
            source_volume - expected_removed
        );
        check_report_interval(
            &report,
            measured - volume_oracle::integrate(&source, 24).0,
            2e-8,
        );
        assert!((measured - volume_oracle::integrate(&treated, 32).0).abs() < 2e-8);
        let step =
            export_audited_operand_step(&treated).expect("higher-degree PH treatment exports");
        assert!(step.contains("CLOSED_SHELL") && step.contains("MANIFOLD_SOLID_BREP"));
    }
}

#[test]
fn rational_spatial_rotation_preserves_curved_rim_geometry() {
    let case = plate();
    let source_recipe = case.recipe("spatial").field("source").unwrap().clone();
    // Composition of two 3-4-5 rotations; no cap normal is an axis direction.
    let matrix = [[9_i64, -20, 12], [12, 15, 16], [-20, 0, 15]];
    let translation = [7_i64, -11, 3];
    let shift = translation.map(|value| value * 25);
    let recipe = json::parse(&format!(r#"{{"family":"affine_image_v1","source":{source_recipe},"transform":{{"matrix":{matrix:?},"translation":{shift:?},"denominator":25}}}}"#)).unwrap();
    let source = interchange::build(&recipe).unwrap();
    for fillet in [false, true] {
        let selected = cases::rim_request(
            source.clone(),
            "cut-spatial",
            "curve-spatial",
            true,
            cases::operation(fillet, SIZE),
        );
        let (treated, report) = accepted(selected);
        check_geometry(&treated, &report);
        let expected =
            case.source_volume() - cases::removed_circle_volume(fillet, 5.0, number(SIZE), true);
        assert!((volume_oracle::integrate(&treated, 24).0 - expected).abs() < 2e-8);
        check_report_interval(
            &report,
            volume_oracle::integrate(&treated, 24).0 - volume_oracle::integrate(&source, 24).0,
            2e-8,
        );
        let inverse = |point: [f64; 3]| {
            std::array::from_fn(|axis| {
                (0..3)
                    .map(|row| {
                        matrix[row][axis] as f64 / 25.0 * (point[row] - translation[row] as f64)
                    })
                    .sum()
            })
        };
        boundary_oracle::check_circle(
            &treated,
            inverse,
            [20.0, 20.0],
            5.0,
            12.0,
            number(SIZE),
            true,
            fillet,
            true,
        );
    }
}
