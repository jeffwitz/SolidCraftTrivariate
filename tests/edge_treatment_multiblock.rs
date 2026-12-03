use num_rational::BigRational;
use num_traits::{Signed, ToPrimitive, Zero};
use solidcraft_trivariate::{
    bracket::BracketBlock,
    complex_audit::{audit_complex, audit_native_model, require_analysis_regularity},
    edge_ops::{
        request::{classify_model, design_face_name},
        treat_edges, CertificateStatus, ConstructionAccuracy, ConstructionReport, EdgeClass,
        EdgeOperation, EdgeTreatmentOutcome, EdgeTreatmentRequest, EdgeTreatmentSelection,
        RationalMeasure, RefusalCode, RegularityMode, SelectionTarget,
    },
    edge_treatment_complex::{audited_operand_geometry, export_audited_operand_step},
    incidence::{BlockSide, CollapsedFaceImage},
    interchange,
    json::{self, Json},
    spatial_certificate::{
        certify_spatial, CertificateBudget, CertificateStatus as SpatialStatus,
        CollapsedGeometryStatus,
    },
};

#[path = "references/multiblock_volume.rs"]
mod volume_oracle;

#[path = "references/multiblock_source_extent.rs"]
mod extent_oracle;

#[derive(Clone, Copy, Debug)]
struct Plate {
    width: i64,
    height: i64,
    depth: i64,
    center: [i64; 2],
    radius: i64,
}

const REGRESSION: Plate = Plate {
    width: 40,
    height: 40,
    depth: 12,
    center: [20, 20],
    radius: 5,
};

fn plate_recipe(plate: Plate, operation_id: &str) -> Json {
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
            w * plate.center[0] + plate.radius * x,
            w * plate.center[1] + plate.radius * y
        )
    })
    .join(",");
    json::parse(&format!(
        r#"{{"family":"sketch_layers_v2","base_operation_id":"{operation_id}","outer":{{"id":"outline","vertices":[[0,0],[{width},0],[{width},{height}],[0,{height}]],"entity_ids":["outer-0","outer-1","outer-2","outer-3"]}},"operations":[{{"id":"bore","operation_id":"bore-op","operation":"remove","z_interval_mm":[0,{depth}],"nurbs_entities":[{{"id":"bore-curve","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{controls}]}}]}}],"height_mm":{depth}}}"#,
        width = plate.width, height = plate.height, depth = plate.depth
    )).unwrap()
}

fn prism_recipe() -> Json {
    json::parse(r#"{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{"id":"outline","vertices":[[0,0],[20,0],[20,12],[0,12]],"entity_ids":["a","b","c","d"]},"operations":[],"height_mm":6}"#).unwrap()
}

fn operation(fillet: bool, numerator: i128, denominator: i128) -> EdgeOperation {
    let size = RationalMeasure {
        numerator,
        denominator,
    };
    if fillet {
        EdgeOperation::Fillet { radius_mm: size }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: size,
            setback_second_mm: size,
        }
    }
}

fn request(
    operand: Json,
    operation_id: &str,
    entity: &str,
    operation: EdgeOperation,
) -> (EdgeTreatmentRequest, usize) {
    let cap = design_face_name(operation_id, "cap_end", None);
    let wall = design_face_name(operation_id, "lateral", Some(entity));
    let chain = classify_model(&operand)
        .expect("source complex classifies")
        .into_iter()
        .find(|chain| {
            chain.class == EdgeClass::C
                && chain.adjacent_design_faces.contains(&cap)
                && chain.adjacent_design_faces.contains(&wall)
        })
        .expect("the selected cap and wall have an explicit design edge");
    let count = chain.partition_edges.len();
    (
        EdgeTreatmentRequest {
            operand,
            selection: EdgeTreatmentSelection {
                target: SelectionTarget::Edge {
                    adjacent_design_faces: chain.adjacent_design_faces,
                    piece_index: chain.piece_index,
                },
                include_tangent_chain: None,
            },
            operation,
            regularity: RegularityMode::Geometric,
            approximation_override_mm: None,
        },
        count,
    )
}

fn accept(request: EdgeTreatmentRequest) -> (Json, ConstructionReport) {
    match treat_edges(request) {
        EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!(
            "the admitted multiblock edge was refused as {code:?}: {}",
            details.explanation
        ),
    }
}

fn altered_first_pole(mut model: Json) -> Json {
    let Json::Object(fields) = &mut model else {
        unreachable!()
    };
    let Json::Array(blocks) = fields.get_mut("blocks").unwrap() else {
        unreachable!()
    };
    let Json::Object(block) = &mut blocks[0] else {
        unreachable!()
    };
    let Json::Array(controls) = block.get_mut("controls").unwrap() else {
        unreachable!()
    };
    let Json::Array(point) = &mut controls[0] else {
        unreachable!()
    };
    point[0] = Json::Number((point[0].number::<i64>().unwrap() + 1).to_string());
    model
}

fn check_treated_replay_rejects_modified_pole(model: &Json) {
    let forged = altered_first_pole(model.clone());
    assert_eq!(
        audited_operand_geometry(&forged),
        Err("native operand geometry does not match its replayed history")
    );
}

fn check_geometry(model: &Json, report: &ConstructionReport) {
    let audit = audit_native_model(model).expect("exact incidence and closed shell must pass");
    assert_eq!(audit.boundary_components, 1);
    assert!(!audit.incidence.collapsed.is_empty());
    assert!(!audit.incidence.interfaces.is_empty());
    assert!(require_analysis_regularity(&audit).is_err());
    let output_ids = audit
        .blocks
        .iter()
        .map(|block| block.block_id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    for block in audit.blocks {
        let standard_valid = match block.collapsed_face_count {
            0 => block.status == SpatialStatus::Valid,
            1 => block
                .collapsed_certificate
                .as_ref()
                .is_some_and(|certificate| {
                    certificate.geometric_validity == CollapsedGeometryStatus::LocalOrientationValid
                }),
            _ => false,
        };
        let terminal = block.terminal_wedge_certificate.as_ref();
        if let Some(certificate) = terminal {
            // This proof is recomputed from the stored controls. A full
            // terminal wedge has a polar face; a radial restriction can
            // remove that face while retaining its singular contact edge.
            if let Some(polar_face) = certificate.polar_face {
                assert_eq!(block.collapsed_face_count, 1);
                assert!(certificate.radial_lower_bound.is_zero());
                let collapsed = audit
                    .incidence
                    .collapsed
                    .iter()
                    .find(|face| face.side.block == block.block_id)
                    .unwrap();
                assert_eq!(collapsed.side.axis, polar_face.face_axis);
                assert_eq!(collapsed.side.upper, polar_face.upper);
                assert!(
                    matches!(&collapsed.image, CollapsedFaceImage::Curve { direction, .. }
                    if *direction == polar_face.collapse_axis)
                );
            } else {
                assert_eq!(block.collapsed_face_count, 0);
                assert!(certificate.radial_lower_bound.is_positive());
            }
        }
        assert!(
            standard_valid || terminal.is_some(),
            "{} has no geometric certificate",
            block.block_id
        );
    }
    assert_eq!(report.chains.len(), 1);
    assert!(
        report.chains[0]
            .affected_blocks
            .iter()
            .all(|id| output_ids.contains(id)),
        "affected-block report must name current output blocks"
    );
    assert_eq!(report.chains[0].class, EdgeClass::C);
    assert_eq!(report.chains[0].regularity, RegularityMode::Geometric);
    for name in [
        "shell_incidence_and_face_lineage",
        "geometric_map_orientation",
        "corner_material_coverage",
    ] {
        let certificate = report.chains[0]
            .certificates
            .iter()
            .find(|item| item.name == name)
            .expect("the complete geometric construction requires this certificate");
        assert_eq!(certificate.status, CertificateStatus::Valid);
    }
    audited_operand_geometry(model).expect("the public history must replay and re-audit");
}

fn source_volume(plate: Plate) -> f64 {
    ((plate.width * plate.height) as f64
        - std::f64::consts::PI * (plate.radius * plate.radius) as f64)
        * plate.depth as f64
}

fn removed_volume(fillet: bool, length: f64, size: f64) -> f64 {
    length
        * size.powi(2)
        * if fillet {
            1.0 - std::f64::consts::PI / 4.0
        } else {
            0.5
        }
}

fn measure(value: RationalMeasure) -> f64 {
    value.numerator as f64 / value.denominator as f64
}

fn check_volume(
    source: &Json,
    model: &Json,
    report: &ConstructionReport,
    expected_source: f64,
    expected_removed: f64,
    scale: f64,
) {
    let (before, before_det) = volume_oracle::integrate(source, 24);
    let (after, after_det) = volume_oracle::integrate(model, 24);
    assert!(
        before_det > 0.0 && after_det > 0.0,
        "an interior sampled Jacobian is not positive"
    );
    let tolerance = 2e-8 * scale.powi(3);
    assert!(
        (before - expected_source).abs() < tolerance,
        "source volume {before} differs from independent analytic {expected_source}"
    );
    assert!(
        (after - (expected_source - expected_removed)).abs() < tolerance,
        "result volume {after} differs from independent analytic {}",
        expected_source - expected_removed
    );
    assert!(
        (before - after - expected_removed).abs() < tolerance,
        "removed volume {} differs from analytic {expected_removed}",
        before - after
    );
    let chain = &report.chains[0];
    let report_error = chain
        .signed_volume_error_bound_mm3
        .map(measure)
        .unwrap_or(0.0);
    assert!(
        (measure(chain.signed_volume_change_mm3) + expected_removed).abs()
            <= report_error + tolerance,
        "the reported volume interval misses the analytic value"
    );
}

fn export_for_external_oracle(name: &str, model: &Json) {
    if let Some(directory) = std::env::var_os("MULTIBLOCK_EXPORT_DIR") {
        let directory = std::path::PathBuf::from(directory);
        std::fs::create_dir_all(&directory).unwrap();
        std::fs::write(directory.join(format!("{name}.json")), model.to_string()).unwrap();
        std::fs::write(
            directory.join(format!("{name}.step")),
            export_audited_operand_step(model).expect("native boundary exports"),
        )
        .unwrap();
    }
}

#[test]
fn multiblock_cap_edge_preserves_the_perforated_plate_and_analytic_volume() {
    let original = interchange::build(&plate_recipe(REGRESSION, "stock-op")).unwrap();
    let (initial_volume, minimum_det) = volume_oracle::integrate(&original, 24);
    assert!(minimum_det > 0.0);
    assert!(
        (initial_volume - source_volume(REGRESSION)).abs() < 2e-8,
        "the independent source-volume oracle must be valid before treatment"
    );
    export_for_external_oracle("source", &original);
    for fillet in [true, false] {
        let (selected, spans) = request(
            original.clone(),
            "stock-op",
            "outer-0",
            operation(fillet, 1, 4),
        );
        assert!(
            spans > 1,
            "this regression must exercise a real multiblock design edge"
        );
        let snapshot = original.to_string();
        let (treated, report) = accept(selected);
        assert_eq!(snapshot, original.to_string());
        check_geometry(&treated, &report);
        check_treated_replay_rejects_modified_pole(&treated);
        assert_eq!(report.chains[0].accuracy, ConstructionAccuracy::Exact);
        check_volume(
            &original,
            &treated,
            &report,
            source_volume(REGRESSION),
            removed_volume(fillet, 40.0, 0.25),
            1.0,
        );
        let (q32, _) = volume_oracle::integrate(&treated, 32);
        let (q24, _) = volume_oracle::integrate(&treated, 24);
        assert!(
            (q32 - q24).abs() < 2e-8,
            "the independent quadrature must be resolved"
        );
        export_for_external_oracle(if fillet { "fillet" } else { "chamfer" }, &treated);
    }
}

#[test]
fn second_nonadjacent_treatment_replays_on_the_same_multiblock_plate() {
    let original = interchange::build(&plate_recipe(REGRESSION, "stock-op")).unwrap();
    let (first, count) = request(
        original.clone(),
        "stock-op",
        "outer-0",
        operation(true, 1, 4),
    );
    assert!(count > 1);
    let (once, first_report) = accept(first);
    check_geometry(&once, &first_report);
    let (second, count) = request(once.clone(), "stock-op", "outer-2", operation(true, 1, 20));
    assert!(
        count > 1,
        "the second edge also crosses multiple current blocks"
    );
    let (twice, report) = accept(second);
    check_geometry(&twice, &report);
    check_treated_replay_rejects_modified_pole(&twice);
    let first_removed = removed_volume(true, 40.0, 0.25);
    check_volume(
        &once,
        &twice,
        &report,
        source_volume(REGRESSION) - first_removed,
        removed_volume(true, 40.0, 0.05),
        1.0,
    );
    let history = twice
        .field("solidcraft_operand")
        .unwrap()
        .field("operations")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(history.len(), 2);
    assert!(history
        .iter()
        .all(|op| op.field("engine").unwrap().text().unwrap() == "treat_edges_v1"));
    assert!(history
        .iter()
        .all(|op| op.field("selection_space").unwrap().text().unwrap() == "current"));
    export_for_external_oracle("twice", &twice);
}

fn placed_recipe(source: Json, permutation: usize, scale: i64, translation: [i64; 3]) -> Json {
    let rotations = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
        [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
        [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
        [[1, 0, 0], [0, 0, -1], [0, 1, 0]],
    ];
    let matrix = rotations[permutation].map(|row| row.map(|entry| entry * scale));
    json::parse(&format!(r#"{{"family":"affine_image_v1","source":{source},"transform":{{"matrix":{matrix:?},"translation":{translation:?},"denominator":1}}}}"#)).unwrap()
}

#[test]
fn the_curved_source_supports_audited_step_export_and_affine_placement() {
    let recipe = plate_recipe(REGRESSION, "stock-op");
    for (name, recipe, volume_scale) in [
        ("source", recipe.clone(), 1.0),
        (
            "placed_source",
            placed_recipe(recipe, 4, 2, [7, -9, 4]),
            8.0,
        ),
    ] {
        let model = interchange::build(&recipe).unwrap();
        let report = interchange::audit(&model).unwrap();
        assert_eq!(report.field("status").unwrap().text().unwrap(), "valid");
        assert!(
            report
                .field("determinant_lower_bound_mm3")
                .unwrap()
                .number::<f64>()
                .unwrap()
                > 0.0
        );
        let audit = audit_native_model(&model).unwrap();
        assert_eq!(audit.boundary_components, 1);
        assert!(!audit.incidence.interfaces.is_empty());
        assert!(audit
            .blocks
            .iter()
            .all(|block| block.status == SpatialStatus::Valid));
        let (volume, minimum_det) = volume_oracle::integrate(&model, 24);
        assert!(minimum_det > 0.0);
        assert!((volume - source_volume(REGRESSION) * volume_scale).abs() < 2e-8 * volume_scale);
        let step =
            export_audited_operand_step(&model).expect("the already certified source must export");
        assert!(step.contains("CLOSED_SHELL") && step.contains("MANIFOLD_SOLID_BREP"));
        export_for_external_oracle(name, &model);

        // Admitting the source method must not bypass canonical coefficient
        // replay: changing a stored pole still invalidates audit and export.
        let forged = altered_first_pole(model);
        assert!(interchange::audit(&forged).is_err());
        assert!(export_audited_operand_step(&forged).is_err());
    }
}

#[test]
fn seeded_multiblock_corpus_is_invariant_under_rigid_motion_and_uniform_scale() {
    let mut state = 0x5eed_2026_1201_u64;
    let mut next = |limit: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 33) % limit) as i64
    };
    let mut admitted = 0;
    for case in 0..50 {
        let width = 32 + 4 * next(5);
        let height = 32 + 4 * next(5);
        let plate = Plate {
            width,
            height,
            depth: 8 + next(9),
            center: [width / 2 + next(3) - 1, height / 2 + next(3) - 1],
            radius: 3 + next(4),
        };
        let scale = 1 + next(3);
        let translation = [next(31) - 15, next(31) - 15, next(31) - 15];
        let operation_id = format!("generated-stock-{case}");
        let recipe = placed_recipe(
            plate_recipe(plate, &operation_id),
            case % 6,
            scale,
            translation,
        );
        let original = interchange::build(&recipe).unwrap_or_else(|e| panic!("case {case}: {e}"));
        let fillet = case % 2 == 0;
        let (mut selected, spans) = request(
            original.clone(),
            &operation_id,
            "outer-0",
            operation(fillet, i128::from(scale), 4),
        );
        assert!(spans > 1, "case {case} is not a multiblock edge");
        // Every contact cut must stay inside its selected source span. The
        // generated partition can contain much thinner spans than the whole
        // plate: keep all 50 geometries/placements and use an independently
        // measured endpoint width, rather than filtering difficult cases.
        // The original oversized request for case 19 is tested separately.
        let (extent, counted_spans) =
            extent_oracle::minimum_extent(&original, &operation_id, "outer-0");
        assert_eq!(counted_spans, spans);
        let mut radius = BigRational::new(scale.into(), 4.into());
        while radius >= extent {
            radius /= BigRational::from_integer(2.into());
        }
        selected.operation = operation(
            fillet,
            radius.numer().to_i128().unwrap(),
            radius.denom().to_i128().unwrap(),
        );
        eprintln!("case {case}: {plate:?}, permutation {}, scale {scale}, translation {translation:?}, extent {extent}, size {radius}", case % 6);
        let (treated, report) = accept(selected);
        check_geometry(&treated, &report);
        assert_eq!(
            report.chains[0].accuracy,
            ConstructionAccuracy::Exact,
            "case {case}"
        );
        let scale = scale as f64;
        check_volume(
            &original,
            &treated,
            &report,
            source_volume(plate) * scale.powi(3),
            removed_volume(fillet, plate.width as f64 * scale, radius.to_f64().unwrap()),
            scale,
        );
        admitted += 1;
    }
    assert_eq!(admitted, 50);
}

#[test]
fn generated_case_19_preserves_the_original_oversize_refusal() {
    let plate = Plate {
        width: 48,
        height: 32,
        depth: 14,
        center: [25, 17],
        radius: 5,
    };
    let original = interchange::build(&placed_recipe(
        plate_recipe(plate, "generated-stock-19"),
        1,
        1,
        [-3, 12, 8],
    ))
    .unwrap();
    let (selected, spans) = request(
        original.clone(),
        "generated-stock-19",
        "outer-0",
        operation(false, 1, 4),
    );
    let (extent, counted_spans) =
        extent_oracle::minimum_extent(&original, "generated-stock-19", "outer-0");
    assert!(spans > 1);
    assert_eq!(counted_spans, spans);
    assert_eq!(extent, BigRational::new(7.into(), 96.into()));
    assert!(BigRational::new(1.into(), 4.into()) > extent);
    match treat_edges(selected) {
        EdgeTreatmentOutcome::Refused {
            code,
            previous_model,
            ..
        } => {
            assert_eq!(code, RefusalCode::SizeExceedsLocalLimit);
            assert_eq!(previous_model.to_string(), original.to_string());
        }
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("the original oversized case 19 was accepted")
        }
    }
}

#[test]
fn exact_cut_storage_limit_is_an_atomic_arithmetic_refusal() {
    let plate = Plate {
        width: 36,
        height: 32,
        depth: 9,
        center: [19, 16],
        radius: 4,
    };
    let original = interchange::build(&placed_recipe(
        plate_recipe(plate, "generated-stock-18"),
        0,
        1,
        [-1, 15, 7],
    ))
    .unwrap();
    let (selected, spans) = request(
        original.clone(),
        "generated-stock-18",
        "outer-0",
        operation(true, 17, 128),
    );
    let (extent, counted_spans) =
        extent_oracle::minimum_extent(&original, "generated-stock-18", "outer-0");
    assert!(spans > 1);
    assert_eq!(counted_spans, spans);
    assert_eq!(extent, BigRational::new(17.into(), 64.into()));
    assert!(BigRational::new(17.into(), 128.into()) < extent);
    // The independently reduced collar child has gcd 1 and a homogeneous
    // Y coefficient 79_902_864_588_807_340_032, larger than i64::MAX. This
    // storage refusal must not be reported as a negative geometric proof.
    match treat_edges(selected) {
        EdgeTreatmentOutcome::Refused {
            code,
            details,
            previous_model,
        } => {
            assert_eq!(code, RefusalCode::ArithmeticOverflow);
            assert!(details
                .explanation
                .contains("mapped_cut_child_control_exceeds_i64"));
            assert_eq!(previous_model.to_string(), original.to_string());
        }
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("the exact cut exceeded integer storage without refusal")
        }
    }
}

#[test]
fn multiblock_near_misses_are_typed_and_atomic() {
    let original = interchange::build(&plate_recipe(REGRESSION, "stock-op")).unwrap();
    let (valid, _) = request(
        original.clone(),
        "stock-op",
        "outer-0",
        operation(true, 1, 4),
    );
    let mut wrong_piece = valid.clone();
    if let SelectionTarget::Edge { piece_index, .. } = &mut wrong_piece.selection.target {
        *piece_index += 1;
    }
    let mut too_large = valid.clone();
    too_large.operation = operation(true, 2 * i128::from(REGRESSION.depth), 1);
    let mut analysis = valid;
    analysis.regularity = RegularityMode::Analysis;
    for (request, expected) in [
        (wrong_piece, RefusalCode::HostIdentificationFailed),
        (too_large, RefusalCode::SizeExceedsLocalLimit),
        (analysis, RefusalCode::AnalysisModeUnavailable),
    ] {
        match treat_edges(request) {
            EdgeTreatmentOutcome::Refused {
                code,
                previous_model,
                ..
            } => {
                assert_eq!(code, expected);
                assert_eq!(previous_model.to_string(), original.to_string());
            }
            EdgeTreatmentOutcome::Accepted { .. } => panic!("an unadmitted request was accepted"),
        }
    }
}

#[test]
fn the_original_folded_child_still_fails_the_geometric_certificate() {
    // Frozen child face0_z0_768_a0_1of2_a2_47of48 from 8786848, before the
    // faulty cap-edge candidate was refused atomically. Its interior fold is
    // independent of the contact rail and must never be accepted by relaxing
    // the boundary-degeneracy rule.
    let controls: [[i64; 4]; 8] = [
        [0, 0, 0, 6912],
        [0, 0, 81216, 6912],
        [0, 69120, 0, 6912],
        [0, 69120, 81216, 6912],
        [34560, 1728, 0, 6912],
        [0, 1728, 81216, 6912],
        [23040, 58752, 0, 6912],
        [23040, 58752, 81216, 6912],
    ];
    let parameter = [
        BigRational::new(1.into(), 2.into()),
        BigRational::new(1.into(), 1000.into()),
        BigRational::new(999.into(), 1000.into()),
    ];
    let mut jacobian: [[BigRational; 3]; 3] =
        std::array::from_fn(|_| std::array::from_fn(|_| BigRational::zero()));
    for (index, control) in controls.iter().enumerate() {
        let bits = [index / 4, (index / 2) % 2, index % 2];
        for direction in 0..3 {
            let coefficient = (0..3)
                .map(|axis| {
                    if axis == direction {
                        if bits[axis] == 0 {
                            BigRational::from_integer((-1).into())
                        } else {
                            BigRational::from_integer(1.into())
                        }
                    } else if bits[axis] == 0 {
                        BigRational::from_integer(1.into()) - &parameter[axis]
                    } else {
                        parameter[axis].clone()
                    }
                })
                .product::<BigRational>();
            for coordinate in 0..3 {
                jacobian[direction][coordinate] +=
                    &coefficient * BigRational::new(control[coordinate].into(), control[3].into());
            }
        }
    }
    let [a, b, c] = jacobian;
    let determinant = &a[0] * (&b[1] * &c[2] - &b[2] * &c[1])
        - &a[1] * (&b[0] * &c[2] - &b[2] * &c[0])
        + &a[2] * (&b[0] * &c[1] - &b[1] * &c[0]);
    // The exact determinant is 235*(9*u*w-10*u+60*v*w-20*v-60*w+60)/24.
    assert_eq!(
        determinant,
        BigRational::new((-237679).into(), 60000.into())
    );
    assert!(determinant.is_negative());
    let certificate = certify_spatial([1, 1, 1], &controls, CertificateBudget::default());
    assert_eq!(certificate.status, SpatialStatus::Invalid);
    let block = BracketBlock {
        id: "frozen-folded-child".into(),
        degrees: [1, 1, 1],
        controls: controls.to_vec(),
    };
    let faces = (0..3)
        .flat_map(|axis| {
            [false, true].map(|upper| {
                (
                    BlockSide {
                        block: block.id.clone(),
                        axis,
                        upper,
                    },
                    format!("witness-{axis}-{upper}"),
                )
            })
        })
        .collect::<Vec<_>>();
    let audit = audit_complex(&[block], &faces)
        .expect("the frozen single block has six sewn boundary faces");
    assert_eq!(audit.incidence.exterior.len(), 6);
    assert_eq!(audit.blocks[0].status, SpatialStatus::Invalid);
    assert!(audit.blocks[0].terminal_wedge_certificate.is_none());
}

#[test]
fn single_block_baseline_second_treatment_replays() {
    let original = interchange::build(&prism_recipe()).unwrap();
    let (first, _) = request(original, "stock-op", "a", operation(true, 1, 4));
    let (once, _) = accept(first);
    let (second, _) = request(once, "stock-op", "c", operation(true, 1, 20));
    let (twice, _) = accept(second);
    audited_operand_geometry(&twice).expect("both operations replay on the single-block baseline");
    check_treated_replay_rejects_modified_pole(&twice);
}

#[test]
fn opposite_chamfer_crosses_existing_layer_with_fixed_cells() {
    let source = interchange::build(&prism_recipe()).unwrap();
    let (first, _) = accept(request(source, "stock-op", "d", operation(false, 1, 4)).0);
    let cells = first.field("blocks").unwrap().items().unwrap();
    for too_large in [6, 12] {
        let over = request(
            first.clone(),
            "stock-op",
            "b",
            operation(false, too_large, 1),
        );
        match treat_edges(over.0) {
            EdgeTreatmentOutcome::Refused {
                code,
                previous_model,
                ..
            } => {
                assert_eq!(code, RefusalCode::SizeExceedsLocalLimit);
                assert_eq!(previous_model, first);
            }
            _ => panic!("a chamfer at or beyond the full wall depth must refuse"),
        }
    }
    let (second, report) =
        accept(request(first.clone(), "stock-op", "b", operation(false, 2, 1)).0);
    let next = second.field("blocks").unwrap().items().unwrap();
    assert_eq!(cells.len(), next.len());
    let changed = cells.iter().zip(next).filter(|(a, b)| a != b).count();
    assert_eq!(changed, 2);
    for row in first.field("design_faces").unwrap().items().unwrap() {
        if row
            .field("lineage")
            .unwrap()
            .field("role")
            .unwrap()
            .text()
            .unwrap()
            != "treatment"
        {
            continue;
        }
        let id = row.field("block").unwrap();
        assert!(second
            .field("design_faces")
            .unwrap()
            .items()
            .unwrap()
            .contains(row));
        let old = cells.iter().find(|c| c.field("id").unwrap() == id).unwrap();
        assert!(
            next.contains(old),
            "the previous bevel must retain its controls"
        );
    }
    let (v, _) = volume_oracle::integrate(&second, 12);
    assert!((v - (20. * 12. * 6. - 12. * (0.25f64.powi(2) + 4.) / 2.)).abs() < 1e-8);
    assert_eq!(report.chains[0].signed_volume_change_mm3.numerator, -24);
    let _ = audited_operand_geometry(&second).unwrap();
    assert!(export_audited_operand_step(&second).is_ok());
    check_treated_replay_rejects_modified_pole(&second);
}
