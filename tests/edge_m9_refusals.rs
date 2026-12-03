use solidcraft_trivariate::{
    edge_ops::{self, request::*, *},
    interchange,
    json::{self, Json},
};

fn square_prism() -> Json {
    let recipe = json::parse(
        r#"{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{"id":"outline","vertices":[[0,0],[20,0],[20,12],[0,12]],"entity_ids":["a","b","c","d"]},"operations":[],"height_mm":6}"#,
    )
    .expect("square prism recipe is valid");
    interchange::build(&recipe).expect("square prism is built")
}

fn request(operand: Json) -> EdgeTreatmentRequest {
    EdgeTreatmentRequest {
        operand,
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Face {
                design_face: design_face_name("stock-op", "cap_end", None),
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
    }
}

fn blind_pocket() -> Json {
    let recipe = json::parse(
        r#"{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{"id":"outline","vertices":[[0,0],[30,0],[30,24],[0,24]],"entity_ids":["a","b","c","d"]},"operations":[{"operation_id":"pocket-op","id":"pocket","vertices":[[10,8],[20,8],[20,16],[10,16]],"entity_ids":["p0","p1","p2","p3"],"z_interval_mm":[0,5],"operation":"remove"}],"height_mm":10}"#,
    )
    .expect("blind-pocket recipe is valid");
    interchange::build(&recipe).expect("blind-pocket source is built")
}

#[test]
fn concave_pocket_floor_edge_is_a_typed_atomic_refusal() {
    let source = blind_pocket();
    let floor_chain = classify_model(&source)
        .expect("the source has semantic crease lineage")
        .into_iter()
        .find(|chain| chain.class == EdgeClass::F)
        .expect("the pocket floor has a concave floor-wall edge");
    let mut selected = request(source.clone());
    selected.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: floor_chain.adjacent_design_faces,
        piece_index: floor_chain.piece_index,
    };

    match edge_ops::treat_edges(selected) {
        EdgeTreatmentOutcome::Refused {
            code: RefusalCode::UnsupportedEdgeClass,
            previous_model,
            ..
        } => assert_eq!(previous_model, source),
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!(
            "floor edge refusal must report unsupported F construction, got {code:?}: {}",
            details.explanation
        ),
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("the single-affine-tile constructor must not accept a concave F edge")
        }
    }
}

#[test]
fn wall_selection_mixing_cap_and_vertical_edges_is_a_typed_atomic_refusal() {
    let source = square_prism();
    let mut selected = request(source.clone());
    selected.selection.target = SelectionTarget::Face {
        design_face: design_face_name("stock-op", "lateral", Some("a")),
    };

    match edge_ops::treat_edges(selected) {
        EdgeTreatmentOutcome::Refused {
            code:
                RefusalCode::JunctionUnsupported {
                    kind: JunctionKind::UnsupportedCreaseCount,
                },
            previous_model,
            ..
        } => assert_eq!(previous_model, source),
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!(
            "multi-edge face selection must report an unsupported crease count, got {code:?}: {}",
            details.explanation
        ),
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("a wall expanding to cap and vertical edges must not be partially treated")
        }
    }
}

#[test]
fn requested_cross_entity_tangent_chain_is_a_typed_atomic_refusal() {
    let source = square_prism();
    let mut selected = request(source.clone());
    selected.selection.include_tangent_chain = Some(true);

    match edge_ops::treat_edges(selected) {
        EdgeTreatmentOutcome::Refused {
            code:
                RefusalCode::JunctionUnsupported {
                    kind: JunctionKind::UnsupportedCornerGeometry,
                },
            previous_model,
            ..
        } => assert_eq!(previous_model, source),
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!(
            "tangent-chain expansion must report an unsupported junction, got {code:?}: {}",
            details.explanation
        ),
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("unqualified tangent-chain expansion must not be partially treated")
        }
    }
}
