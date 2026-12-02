use solidcraft_trivariate::{
    edge_ops::{
        self,
        request::{classify_model, design_face_name, ClassifiedChain},
        EdgeClass, EdgeOperation, EdgeTreatmentOutcome, EdgeTreatmentRequest,
        EdgeTreatmentSelection, RationalMeasure, RefusalCode, RegularityMode, SelectionTarget,
    },
    face_profile_extrusion::{build_with_lineage, FaceProfileExtrusion},
    interchange,
};

fn rational_circle_tool() -> solidcraft_trivariate::json::Json {
    let r = 5.0;
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let spans = vec![
        vec![[r, 0.0, 1.0], [r * w, r * w, w], [0.0, r, 1.0]],
        vec![[0.0, r, 1.0], [-r * w, r * w, w], [-r, 0.0, 1.0]],
        vec![[-r, 0.0, 1.0], [-r * w, -r * w, w], [0.0, -r, 1.0]],
        vec![[0.0, -r, 1.0], [r * w, -r * w, w], [r, 0.0, 1.0]],
    ];
    let source = FaceProfileExtrusion {
        spans,
        bounds: [[-8.0, 8.0], [-8.0, 8.0]],
        thickness: 6.0,
        depth: 3.0,
        operation: "tool".into(),
        frame: [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        tolerance: 1e-6,
    };
    let ids = vec!["circle-entity".to_owned(); 4];
    build_with_lineage(&source, "profile-op", &ids).unwrap()
}

fn semantic_chains() -> (String, String, String) {
    (
        design_face_name("profile-op", "cap_start", None),
        design_face_name("profile-op", "cap_end", None),
        design_face_name("profile-op", "lateral", Some("circle-entity")),
    )
}

fn assert_semantic_chains(chains: &[ClassifiedChain]) {
    let (start, end, wall) = semantic_chains();
    assert_eq!(chains.len(), 2);
    assert!(chains.iter().all(|chain| chain.class == EdgeClass::C));
    let pairs = chains
        .iter()
        .map(|chain| chain.adjacent_design_faces.clone())
        .collect::<std::collections::BTreeSet<_>>();
    let mut expected = vec![[start, wall.clone()], [end, wall]];
    for pair in &mut expected {
        pair.sort();
    }
    assert_eq!(pairs, expected.into_iter().collect());
}

#[test]
fn rational_profile_lineage_reaches_semantic_c_preflight_and_atomic_storage_gate() {
    let model = rational_circle_tool();
    assert_eq!(
        interchange::audit(&model)
            .unwrap()
            .field("status")
            .unwrap()
            .text(),
        Ok("valid")
    );
    let chains = classify_model(&model).unwrap();
    assert_semantic_chains(&chains);

    let (start, _, wall) = semantic_chains();
    let mut adjacent_design_faces = [start, wall];
    adjacent_design_faces.sort();
    let outcome = edge_ops::treat_edges(EdgeTreatmentRequest {
        operand: model.clone(),
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces,
                piece_index: 0,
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
    });
    match outcome {
        EdgeTreatmentOutcome::Refused {
            code,
            details,
            previous_model,
        } => {
            // These floating sqrt(1/2) weights are quantized by the input
            // builder. The result is not an exact rational-normal circle;
            // the bounded curved construction reaches its storage gate.
            assert_eq!(code, RefusalCode::ArithmeticOverflow);
            assert!(details.explanation.contains("ArithmeticOverflow"));
            assert_eq!(previous_model, model);
        }
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("the recorded quantized-profile storage limit must remain explicit")
        }
    }
}
