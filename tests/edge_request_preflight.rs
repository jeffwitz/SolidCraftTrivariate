use solidcraft_trivariate::{
    edge_ops::{self, request::*, *},
    interchange,
    json::{self, Json},
};

fn model(x: i32, y: i32, width: i32, height: i32, depth: i32) -> Json {
    let text = format!(
        r#"{{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{{"id":"outline","vertices":[[{x},{y}],[{right},{y}],[{right},{top}],[{x},{top}]],"entity_ids":["a","b","c","d"]}},"operations":[],"height_mm":{depth}}}"#,
        right = x + width,
        top = y + height
    );
    interchange::build(&json::parse(&text).unwrap()).unwrap()
}
fn request(model: Json) -> EdgeTreatmentRequest {
    EdgeTreatmentRequest {
        operand: model,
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
#[test]
fn generated_prisms_classify_semantic_creases_without_accepting_an_edit() {
    for i in 0..50 {
        let source = model(i - 25, 17 - i, 10 + i, 12 + i % 7, 3 + i % 4);
        let chains = classify_model(&source).unwrap();
        assert_eq!(chains.len(), 12);
        assert_eq!(chains.iter().filter(|c| c.class == EdgeClass::V).count(), 4);
        assert_eq!(chains.iter().filter(|c| c.class == EdgeClass::C).count(), 8);
        let selection = request(source.clone());
        assert_eq!(classify_request(&selection).unwrap().len(), 4);
        match edge_ops::treat_edges(selection) {
            EdgeTreatmentOutcome::Refused {
                code,
                details,
                previous_model,
            } => {
                assert_eq!(code, RefusalCode::SectionPlannerRefused);
                assert!(details.explanation.contains("resolved to "));
                assert!(details.explanation.contains("exact block-edge spans"));
                assert_eq!(source.to_string(), previous_model.to_string());
            }
            _ => panic!("volume gate must remain closed"),
        }
    }
}

#[test]
fn edge_request_resolves_the_selected_lineage_pair_before_atomic_refusal() {
    let source = model(-11, 7, 24, 18, 9);
    let chain = classify_model(&source).unwrap().remove(0);
    let mut selected = request(source.clone());
    selected.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: chain.adjacent_design_faces.clone(),
        piece_index: chain.piece_index,
    };
    match edge_ops::treat_edges(selected) {
        EdgeTreatmentOutcome::Refused {
            code,
            details,
            previous_model,
        } => {
            assert_eq!(code, RefusalCode::SectionPlannerRefused);
            assert!(details.explanation.contains("resolved to "));
            assert_eq!(
                details.crease_chains,
                vec![format!("{:?}", chain.adjacent_design_faces)]
            );
            assert_eq!(previous_model, source);
        }
        _ => panic!("an unresolved volumetric backend must refuse atomically"),
    }
}
#[test]
fn missing_lineage_and_unknown_selection_are_typed_and_atomic() {
    let mut source = model(0, 0, 20, 12, 5);
    if let Json::Object(fields) = &mut source {
        if let Some(Json::Array(faces)) = fields.get_mut("design_faces") {
            if let Json::Object(face) = &mut faces[0] {
                face.remove("lineage");
            }
        }
    }
    match treat_edges(request(source.clone())) {
        EdgeTreatmentOutcome::Refused {
            code,
            previous_model,
            ..
        } => {
            assert_eq!(code, RefusalCode::LineageUnavailable);
            assert_eq!(previous_model, source);
        }
        _ => panic!("lineage must be required"),
    }
    let mut req = request(model(0, 0, 20, 12, 5));
    req.selection.target = SelectionTarget::Face {
        design_face: "unknown".into(),
    };
    assert_eq!(
        classify_request(&req).unwrap_err().code,
        RefusalCode::HostIdentificationFailed
    );
}
#[test]
fn offset_failure_preserves_layer_reason() {
    let error = offset_failure(edge_ops::offset::OffsetRefusal::DegenerateHodograph);
    assert_eq!(error.code, RefusalCode::OffsetNotCertifiable);
    assert!(error.details.explanation.contains("DegenerateHodograph"));
}

#[test]
fn blind_pocket_floor_and_opening_have_distinct_classes() {
    let recipe = json::parse(r#"{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{"id":"outline","vertices":[[0,0],[30,0],[30,24],[0,24]],"entity_ids":["a","b","c","d"]},"operations":[{"operation_id":"pocket-op","id":"pocket","vertices":[[10,8],[20,8],[20,16],[10,16]],"entity_ids":["p0","p1","p2","p3"],"z_interval_mm":[0,5],"operation":"remove"}],"height_mm":10}"#).unwrap();
    let model = interchange::build(&recipe).unwrap();
    let chains = classify_model(&model).unwrap();
    assert_eq!(chains.iter().filter(|c| c.class == EdgeClass::F).count(), 4);
    assert!(chains.iter().all(|c| c.class != EdgeClass::X));
}

#[test]
fn malformed_operand_is_not_native() {
    let req = request(Json::Null);
    assert_eq!(
        classify_request(&req).unwrap_err().code,
        RefusalCode::OperandNotNative
    );
}

#[test]
fn semantic_inventory_survives_rigid_changes_and_scaling_of_the_complex() {
    let original = model(0, 0, 20, 12, 6);
    let signature = |m: &Json| {
        classify_model(m)
            .unwrap()
            .into_iter()
            .map(|c| (c.adjacent_design_faces, c.class))
            .collect::<Vec<_>>()
    };
    let expected = signature(&original);
    for variant in 0..5 {
        let mut moved = original.clone();
        let Json::Object(fields) = &mut moved else {
            panic!("model");
        };
        let Some(Json::Array(blocks)) = fields.get_mut("blocks") else {
            panic!("blocks");
        };
        for block in blocks {
            let Json::Object(fields) = block else {
                panic!("block");
            };
            let Some(Json::Array(controls)) = fields.get_mut("controls") else {
                panic!("controls");
            };
            for row in controls {
                let mut h: [i64; 4] = row
                    .items()
                    .unwrap()
                    .iter()
                    .map(|x| x.number::<i64>().unwrap())
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap();
                match variant {
                    0 => {
                        h[0] += 17 * h[3];
                        h[1] -= 9 * h[3];
                        h[2] += 5 * h[3];
                    }
                    1 => {
                        let old = h;
                        h[0] = old[1];
                        h[1] = old[2];
                        h[2] = old[0];
                    }
                    2 => {
                        let old = h;
                        h[0] = -old[1];
                        h[1] = old[0];
                    }
                    3 => {
                        for x in &mut h[..3] {
                            *x *= 2;
                        }
                    }
                    _ => h[3] *= 2,
                }
                *row = Json::Array(h.iter().map(|x| Json::Number(x.to_string())).collect());
            }
        }
        assert_eq!(signature(&moved), expected, "variant {variant}");
    }
}

#[test]
fn nurbs_refusals_keep_original_span_context_and_public_code() {
    use solidcraft_trivariate::edge_ops::{
        offset::OffsetRefusal, offset_nurbs::NurbsOffsetRefusal, request::nurbs_offset_failure,
        RefusalCode,
    };
    let failure = nurbs_offset_failure(NurbsOffsetRefusal::ExactOffset {
        source_span_index: 3,
        source_interval: [-2, 7],
        reason: OffsetRefusal::StoredCoefficientOverflow,
    });
    assert_eq!(failure.code, RefusalCode::ArithmeticOverflow);
    assert!(failure.details.explanation.contains("source_span_index: 3"));
    assert!(failure.details.explanation.contains("[-2, 7]"));
    let failure = nurbs_offset_failure(NurbsOffsetRefusal::JunctionUnsupported {
        left_span: 0,
        right_span: 1,
    });
    assert!(matches!(
        failure.code,
        RefusalCode::JunctionUnsupported { .. }
    ));
}
