use solidcraft_trivariate::{
    edge_ops::{self, request::*, *},
    interchange,
    json::{self, Json},
};

const ORACLE: &str = include_str!("references/edge_treatment_single_cap_oracle.json");

fn field<'a>(object: &'a Json, name: &str) -> &'a Json {
    match object {
        Json::Object(fields) => fields.get(name).unwrap_or_else(|| panic!("missing {name}")),
        _ => panic!("oracle root is not an object"),
    }
}

fn number(object: &Json, name: &str) -> f64 {
    match field(object, name) {
        Json::Number(value) => value.parse().unwrap(),
        _ => panic!("{name} is not numeric"),
    }
}

fn pythagorean_prism() -> Json {
    let recipe = json::parse(
        r#"{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{"id":"outline","vertices":[[0,0],[6,8],[-2,14],[-8,6]],"entity_ids":["edge-0","edge-1","edge-2","edge-3"]},"operations":[],"height_mm":20}"#,
    )
    .unwrap();
    interchange::build(&recipe).unwrap()
}

fn edge_request(model: Json, pair: [String; 2], piece_index: usize) -> EdgeTreatmentRequest {
    EdgeTreatmentRequest {
        operand: model,
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: pair,
                piece_index,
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

#[test]
fn straight_cap_edge_volume_oracle_is_independent_and_reproducible() {
    let oracle = json::parse(ORACLE).unwrap();
    assert_eq!(
        field(&oracle, "schema"),
        &Json::String("edge-treatment-single-cap-oracle/v1".into())
    );
    assert_eq!(
        field(&oracle, "fillet_formula"),
        &Json::String("L*r^2*(1-pi/4)".into())
    );
    assert_eq!(
        field(&oracle, "chamfer_formula"),
        &Json::String("L*d1*d2/2".into())
    );

    let edge_length = number(&oracle, "edge_length_mm");
    let radius = number(&oracle, "radius_mm");
    let setback = number(&oracle, "setback_mm");
    let direction_norm = number(&oracle, "direction_norm");
    let direction = field(&oracle, "edge_direction_integer");
    let Json::Array(direction) = direction else {
        panic!("direction is not an array")
    };
    let squared_norm = direction
        .iter()
        .map(|component| match component {
            Json::Number(value) => value.parse::<f64>().unwrap().powi(2),
            _ => panic!("direction component is not numeric"),
        })
        .sum::<f64>();
    assert!((squared_norm.sqrt() - direction_norm).abs() < 1e-14);

    let fillet = edge_length * radius.powi(2) * (1.0 - std::f64::consts::PI / 4.0);
    let chamfer = edge_length * setback.powi(2) / 2.0;
    assert!((fillet - number(&oracle, "convex_fillet_removed_mm3")).abs() < 1e-13);
    assert!((fillet - number(&oracle, "concave_fillet_added_mm3")).abs() < 1e-13);
    assert!((chamfer - number(&oracle, "convex_chamfer_removed_mm3")).abs() < 1e-13);
    assert!((chamfer - number(&oracle, "concave_chamfer_added_mm3")).abs() < 1e-13);
}

#[test]
fn rotated_pythagorean_prism_resolves_one_class_c_edge_and_typed_near_miss() {
    let source = pythagorean_prism();
    let cap_end = design_face_name("stock-op", "cap_end", None);
    let chain = classify_model(&source)
        .unwrap()
        .into_iter()
        .find(|chain| chain.class == EdgeClass::C && chain.adjacent_design_faces.contains(&cap_end))
        .expect("the rotated prism has a top class-C edge");
    assert_eq!(chain.piece_index, 0);

    let request = edge_request(
        source.clone(),
        chain.adjacent_design_faces.clone(),
        chain.piece_index,
    );
    let selected = classify_request(&request).unwrap();
    assert_eq!(selected.len(), 1);
    assert_eq!(selected[0].class, EdgeClass::C);

    let mut near_miss = request;
    if let SelectionTarget::Edge { piece_index, .. } = &mut near_miss.selection.target {
        *piece_index += 1;
    }
    match edge_ops::treat_edges(near_miss) {
        EdgeTreatmentOutcome::Refused {
            code,
            previous_model,
            ..
        } => {
            assert_eq!(code, RefusalCode::HostIdentificationFailed);
            assert_eq!(previous_model, source);
        }
        _ => panic!("a wrong piece index must fail atomically"),
    }
}
