use solidcraft_trivariate::{
    edge_ops::{request::design_face_name, *},
    embedded_edge_edit::{AuthenticatedEdgeSession, HostProjection},
    json::{parse, Json},
};

fn request(model: Json, cap: &str) -> EdgeTreatmentRequest {
    let mm = RationalMeasure {
        numerator: 1,
        denominator: 1,
    };
    EdgeTreatmentRequest {
        operand: model,
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: [
                    design_face_name("stock-op", cap, None),
                    design_face_name("F2/cut", "through_wall", Some("s1")),
                ],
                piece_index: 0,
            },
            include_tangent_chain: Some(false),
        },
        operation: EdgeOperation::Chamfer {
            setback_first_mm: mm,
            setback_second_mm: mm,
        },
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    }
}

fn same_step_geometry(actual: String, expected: String) {
    // STEP HEADER contains the wall-clock export timestamp. The complete
    // DATA section is the boundary authenticated by the host.
    let section = |s: &str| s.find("\nDATA;\n").expect("STEP DATA section");
    assert!(
        actual[section(&actual)..] == expected[section(&expected)..],
        "projected STEP DATA mismatch"
    );
}

#[test]
fn authenticated_selection_and_projection_match_stateless_replay_and_refuse_changed_input() {
    let source = parse(include_str!(
        "regressions/rounded_stock_cut_lip/rounded-spline-stock.json"
    ))
    .unwrap();
    let EdgeTreatmentOutcome::Accepted { model: initial, .. } =
        treat_edges(request(source, "cap_end"))
    else {
        panic!("upper lip refused")
    };
    let mut changed = initial.clone();
    if let Json::Object(fields) = &mut changed {
        fields.insert("body".into(), Json::Null);
    }
    assert!(
        matches!(AuthenticatedEdgeSession::authenticate(changed.clone()),Err(e) if e.code==RefusalCode::OperandNotNative)
    );
    let session = AuthenticatedEdgeSession::authenticate(initial.clone()).unwrap();
    assert!(
        matches!(session.apply(request(changed,"cap_start")),Err(e) if e.code==RefusalCode::OperandNotNative)
    );
    let session = AuthenticatedEdgeSession::authenticate(initial.clone()).unwrap();
    assert_eq!(session.model(), &initial);
    same_step_geometry(
        session.projection().unwrap().export_step().unwrap(),
        HostProjection::from_operand(&initial)
            .unwrap()
            .export_step()
            .unwrap(),
    );
    let req = request(initial, "cap_start");
    let (model, report, projection) = session.apply(req.clone()).unwrap().into_parts();
    let EdgeTreatmentOutcome::Accepted {
        model: direct,
        report: expected,
    } = treat_edges(req)
    else {
        panic!("lower lip refused")
    };
    assert_eq!(model, direct);
    assert_eq!(report, expected);
    same_step_geometry(
        projection.export_step().unwrap(),
        HostProjection::from_operand(&direct)
            .unwrap()
            .export_step()
            .unwrap(),
    );
}
