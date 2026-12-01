use solidcraft_trivariate::{
    edge_ops::{
        request::{classify_model, design_face_name},
        treat_edges, EdgeClass, EdgeOperation, EdgeTreatmentOutcome, EdgeTreatmentRequest,
        EdgeTreatmentSelection, RationalMeasure, RefusalCode, RegularityMode, SelectionTarget,
    },
    interchange, json,
};

fn square_with_circular_through_bore() -> solidcraft_trivariate::json::Json {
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
    .map(|(x, y, w)| format!("[{}, {}, {}]", w * 20 + 5 * x, w * 20 + 5 * y, w));
    let circle = format!(
        r#"{{"id":"bore-curve","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{}]}}"#,
        controls.join(",")
    );
    let recipe = json::parse(&format!(
        r#"{{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{{"id":"outline","vertices":[[0,0],[40,0],[40,40],[0,40]],"entity_ids":["outer-0","outer-1","outer-2","outer-3"]}},"operations":[{{"id":"bore","operation_id":"bore-op","operation":"remove","z_interval_mm":[0,12],"nurbs_entities":[{circle}]}}],"height_mm":12}}"#
    ))
    .expect("the circular bore recipe is valid JSON");
    interchange::build(&recipe).expect("the exact circular-bore body builds")
}

fn rectangular_prism() -> solidcraft_trivariate::json::Json {
    let recipe = json::parse(
        r#"{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{"id":"outline","vertices":[[0,0],[20,0],[20,12],[0,12]],"entity_ids":["a","b","c","d"]},"operations":[],"height_mm":6}"#,
    )
    .expect("the rectangular prism recipe is valid JSON");
    interchange::build(&recipe).expect("the exact rectangular prism builds")
}

#[test]
fn multiblock_cap_edge_refuses_folded_candidate_atomically() {
    let original = square_with_circular_through_bore();
    let inventory = classify_model(&original).expect("the circular-bore body classifies");
    let expected_pair = [
        design_face_name("stock-op", "cap_end", None),
        design_face_name("stock-op", "lateral", Some("outer-0")),
    ];
    let chain = inventory
        .iter()
        .find(|chain| chain.class == EdgeClass::C && chain.adjacent_design_faces == expected_pair)
        .expect("the stock cap and outer-1 meet along a classified cap edge");
    assert!(
        chain.partition_edges.len() > 1,
        "the design edge is multiblock"
    );
    match treat_edges(EdgeTreatmentRequest {
        operand: original.clone(),
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: chain.adjacent_design_faces.clone(),
                piece_index: chain.piece_index,
            },
            include_tangent_chain: None,
        },
        operation: EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: 1,
                denominator: 4,
            },
        },
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    }) {
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("the known folded multiblock candidate must not be accepted")
        }
        EdgeTreatmentOutcome::Refused {
            code: RefusalCode::CertificateNegative,
            details,
            previous_model,
        } => {
            assert!(details
                .explanation
                .contains("strict geometric certificate is negative"));
            assert_eq!(previous_model.to_string(), original.to_string());
        }
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!(
            "expected a geometric certificate refusal, got {code:?}: {}",
            details.explanation
        ),
    }
}

#[test]
fn single_block_baseline_second_treatment_replays() {
    let original = rectangular_prism();
    let cap = design_face_name("stock-op", "cap_end", None);
    let select = |operand: solidcraft_trivariate::json::Json, entity: &str, denominator: i128| {
        let side = design_face_name("stock-op", "lateral", Some(entity));
        let chain = classify_model(&operand)
            .expect("the current native operand classifies")
            .into_iter()
            .find(|chain| {
                chain.class == EdgeClass::C
                    && chain.adjacent_design_faces.contains(&cap)
                    && chain.adjacent_design_faces.contains(&side)
            })
            .expect("the requested nonadjacent edge exists");
        EdgeTreatmentRequest {
            operand,
            selection: EdgeTreatmentSelection {
                target: SelectionTarget::Edge {
                    adjacent_design_faces: chain.adjacent_design_faces,
                    piece_index: chain.piece_index,
                },
                include_tangent_chain: None,
            },
            operation: EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: 1,
                    denominator,
                },
            },
            regularity: RegularityMode::Geometric,
            approximation_override_mm: None,
        }
    };

    let once = match treat_edges(select(original.clone(), "a", 4)) {
        EdgeTreatmentOutcome::Accepted { model, .. } => model,
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!(
                "the first isolated edge was refused as {code:?}: {}",
                details.explanation
            )
        }
    };
    let twice = match treat_edges(select(once.clone(), "c", 20)) {
        EdgeTreatmentOutcome::Accepted { model, .. } => model,
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!(
                "the nonadjacent second edge was refused as {code:?}: {}",
                details.explanation
            )
        }
    };
    assert_ne!(twice, once);
    assert_ne!(twice, original);
    solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&twice)
        .expect("both operations replay and re-audit on the same body");
}
