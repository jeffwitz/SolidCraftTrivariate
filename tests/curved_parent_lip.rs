use solidcraft_trivariate::{
    edge_ops::{request::design_face_name, *},
    embedded_edge_edit::{audit_operand, HostProjection},
    json::{parse, Json},
};

#[test]
fn spline_opening_on_rounded_stock_keeps_parent_ids_and_replays() {
    let source = parse(include_str!(
        "regressions/rounded_stock_cut_lip/rounded-spline-stock.json"
    ))
    .unwrap();
    let ids = source
        .field("blocks")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|b| b.field("id").unwrap().text().unwrap().to_owned())
        .collect::<std::collections::BTreeSet<_>>();
    let request = EdgeTreatmentRequest {
        operand: source.clone(),
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: [
                    design_face_name("stock-op", "cap_end", None),
                    design_face_name("F2/cut", "through_wall", Some("s1")),
                ],
                piece_index: 0,
            },
            include_tangent_chain: Some(false),
        },
        operation: EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: 1,
                denominator: 4,
            },
        },
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    };
    let mut excessive = request.clone();
    excessive.operation = EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: 3,
            denominator: 1,
        },
    };
    match treat_edges(excessive) {
        EdgeTreatmentOutcome::Refused {
            code,
            previous_model,
            ..
        } => {
            assert_eq!(code, RefusalCode::SizeExceedsLocalLimit);
            assert_eq!(previous_model, source);
        }
        _ => panic!("a radius exceeding the collar depth must be refused"),
    }
    let EdgeTreatmentOutcome::Accepted { model, report } = (match treat_edges(request) {
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!("{code:?}: {}", details.explanation)
        }
        result => result,
    }) else {
        unreachable!()
    };
    assert_eq!(model.field("source_model").unwrap(), &source);
    let body = audit_operand(&model).unwrap();
    assert_eq!(
        body.parents
            .iter()
            .map(|p| p.id.clone())
            .collect::<std::collections::BTreeSet<_>>(),
        ids
    );
    assert_eq!(report.chains.len(), 1);
    // Independent Green integral of the two stored polynomial contour loops
    // and analytic quarter-circle meridian moments (mm³).
    let volume = report.chains[0].signed_volume_change_mm3;
    let error = report.chains[0].signed_volume_error_bound_mm3.unwrap();
    let loss = -(volume.numerator as f64 / volume.denominator as f64);
    assert!(
        (loss - 0.617088446649519).abs()
            <= error.numerator as f64 / error.denominator as f64 + 1e-12
    );
    assert_eq!(report.chains[0].affected_blocks.len(), 6);
    assert!(body
        .boundary_regions
        .iter()
        .any(
            |r| r.lineage.field("role").and_then(Json::text) == Ok("treatment")
                && r.lineage.field("operation_id").and_then(Json::text) == Ok("edge-treatment-2")
        ));
    assert!(HostProjection::from_operand(&model)
        .unwrap()
        .export_step()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
}
