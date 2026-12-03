#[path = "references/treated_profile_cut.rs"]
mod treated_profile_cut;
use solidcraft_trivariate::{
    bracket::BracketBlock,
    edge_ops::{self, request::*, *},
    interchange,
    json::{self, Json},
    RationalBezierMap,
};

fn gauss_legendre(order: usize) -> (Vec<f64>, Vec<f64>) {
    let mut points = Vec::with_capacity(order);
    for i in 0..order {
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (order as f64 + 0.5)).cos();
        let mut derivative = 0.0;
        for _ in 0..40 {
            let (mut p0, mut p1) = (1.0, x);
            for degree in 2..=order {
                let p =
                    ((2 * degree - 1) as f64 * x * p1 - (degree - 1) as f64 * p0) / degree as f64;
                p0 = p1;
                p1 = p;
            }
            let pn = if order == 1 { x } else { p1 };
            let pnm1 = if order == 1 { 1.0 } else { p0 };
            derivative = order as f64 * (x * pn - pnm1) / (x * x - 1.0);
            let next = x - pn / derivative;
            if (next - x).abs() < 2e-16 {
                x = next;
                break;
            }
            x = next;
        }
        points.push((
            (x + 1.0) / 2.0,
            1.0 / ((1.0 - x * x) * derivative * derivative),
        ));
    }
    points.sort_by(|a, b| a.0.total_cmp(&b.0));
    (
        points.iter().map(|point| point.0).collect(),
        points.iter().map(|point| point.1).collect(),
    )
}

fn integrated_volume(blocks: &[BracketBlock]) -> f64 {
    let (nodes, weights) = gauss_legendre(32);
    blocks
        .iter()
        .map(|block| {
            let map = RationalBezierMap::new(
                block.degrees,
                block
                    .controls
                    .iter()
                    .map(|control| control.map(|value| value as f64))
                    .collect(),
            )
            .unwrap();
            let mut volume = 0.0;
            for (i, u) in nodes.iter().copied().enumerate() {
                for (j, v) in nodes.iter().copied().enumerate() {
                    for (k, w) in nodes.iter().copied().enumerate() {
                        let [a, b, c] = map.evaluate([u, v, w]).unwrap().jacobian_columns;
                        let det = a[0] * (b[1] * c[2] - b[2] * c[1])
                            - b[0] * (a[1] * c[2] - a[2] * c[1])
                            + c[0] * (a[1] * b[2] - a[2] * b[1]);
                        volume += weights[i] * weights[j] * weights[k] * det;
                    }
                }
            }
            volume
        })
        .sum()
}

fn decoded_blocks(model: &Json) -> Vec<BracketBlock> {
    model
        .field("blocks")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|block| BracketBlock {
            id: block.field("id").unwrap().text().unwrap().to_owned(),
            degrees: block
                .field("degrees")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(Json::number::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .unwrap()
                .try_into()
                .unwrap(),
            controls: block
                .field("controls")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(|control| {
                    control
                        .items()
                        .unwrap()
                        .iter()
                        .map(Json::number::<i64>)
                        .collect::<Result<Vec<_>, _>>()
                        .unwrap()
                        .try_into()
                        .unwrap()
                })
                .collect(),
        })
        .collect()
}

fn model(x: i32, y: i32, width: i32, height: i32, depth: i32) -> Json {
    let text = format!(
        r#"{{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{{"id":"outline","vertices":[[{x},{y}],[{right},{y}],[{right},{top}],[{x},{top}]],"entity_ids":["a","b","c","d"]}},"operations":[],"height_mm":{depth}}}"#,
        right = x + width,
        top = y + height
    );
    interchange::build(&json::parse(&text).unwrap()).unwrap()
}

fn rotated_square_prism() -> Json {
    let recipe = json::parse(
        r#"{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{"id":"outline","vertices":[[0,0],[10,10],[0,20],[-10,10]],"entity_ids":["a","b","c","d"]},"operations":[],"height_mm":20}"#,
    )
    .unwrap();
    interchange::build(&recipe).unwrap()
}
fn line_entity(id: &str, a: [i64; 2], b: [i64; 2]) -> String {
    format!(
        r#"{{"id":"{id}","degree":1,"knots":[0,0,1,1],"controls":[[{},{},1],[{},{},1]]}}"#,
        a[0], a[1], b[0], b[1]
    )
}

fn circle_entity(id: &str, cx: i64, cy: i64, radius: i64) -> String {
    let base = [
        (1_i64, 0_i64, 1_i64),
        (1, 1, 1),
        (0, 2, 2),
        (-2, 2, 2),
        (-4, 0, 4),
        (-4, -4, 4),
        (0, -8, 8),
        (8, -8, 8),
        (16, 0, 16),
    ];
    let controls = base
        .iter()
        .map(|&(x, y, w)| format!("[{}, {}, {}]", w * cx + radius * x, w * cy + radius * y, w))
        .collect::<Vec<_>>()
        .join(",");
    format!(
        r#"{{"id":"{id}","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{controls}]}}"#
    )
}

fn square_with_circular_through_bore() -> Json {
    let vertices = [[0_i64, 0_i64], [40, 0], [40, 40], [0, 40]];
    let outer = vertices
        .iter()
        .enumerate()
        .map(|(index, a)| line_entity(&format!("outer-{index}"), *a, vertices[(index + 1) % 4]))
        .collect::<Vec<_>>()
        .join(",");
    let bore = circle_entity("bore-circle", 20, 20, 5);
    let recipe = json::parse(&format!(
        r#"{{"family":"sketch_layers_v2","base_operation_id":"stock-op","outer":{{"id":"outline","nurbs_entities":[{outer}]}},"operations":[{{"id":"bore","operation_id":"bore-op","operation":"remove","z_interval_mm":[0,12],"nurbs_entities":[{bore}]}}],"height_mm":12}}"#
    ))
    .expect("the circular bore recipe is valid JSON");
    interchange::build(&recipe).expect("the exact circular bore body builds")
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
fn generated_rectangular_prisms_accept_all_four_cap_fillets() {
    for i in 0..50 {
        let source = model(i - 25, 17 - i, 10 + i, 12 + i % 7, 3 + i % 4);
        let chains = classify_model(&source).unwrap();
        assert_eq!(chains.len(), 12);
        assert_eq!(chains.iter().filter(|c| c.class == EdgeClass::V).count(), 4);
        assert_eq!(chains.iter().filter(|c| c.class == EdgeClass::C).count(), 8);
        let selection = request(source);
        assert_eq!(classify_request(&selection).unwrap().len(), 4);
        match edge_ops::treat_edges(selection) {
            EdgeTreatmentOutcome::Accepted { report, .. } => assert_eq!(report.chains.len(), 4),
            EdgeTreatmentOutcome::Refused { code, details, .. } => {
                panic!("prism {i}: {code:?}: {}", details.explanation)
            }
        }
    }
}

#[test]
fn edge_request_builds_and_replays_one_audited_cap_edge_treatment() {
    let source = model(-11, 7, 24, 18, 9);
    let chain = classify_model(&source).unwrap().remove(0);
    let mut selected = request(source.clone());
    selected.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: chain.adjacent_design_faces.clone(),
        piece_index: chain.piece_index,
    };
    let EdgeTreatmentOutcome::Accepted {
        model: treated,
        report,
    } = edge_ops::treat_edges(selected)
    else {
        panic!("one exact affine cap edge should produce an audited native treatment")
    };
    assert_eq!(report.chains.len(), 1);
    assert_eq!(report.chains[0].class, EdgeClass::C);
    assert_eq!(report.chains[0].accuracy, ConstructionAccuracy::Exact);
    let replayed =
        solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&treated)
            .expect("accepted operation must replay and re-audit");
    assert_eq!(
        replayed.field("schema").unwrap().text().unwrap(),
        "audited_treated_block_complex_v1"
    );
    assert_eq!(replayed.field("blocks").unwrap().items().unwrap().len(), 4);
    let operations = treated
        .field("solidcraft_operand")
        .unwrap()
        .field("operations")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(operations.len(), 1);
    assert_eq!(
        operations[0].field("engine").unwrap().text().unwrap(),
        "treat_edges_v1"
    );
    assert_eq!(
        operations[0]
            .field("selection_space")
            .unwrap()
            .text()
            .unwrap(),
        "current"
    );
    assert_eq!(
        operations[0].field("approximation_tolerance_mm").unwrap(),
        &json::parse("[1,1000]").unwrap()
    );
    assert_eq!(
        operations[0]
            .field("operation")
            .unwrap()
            .field("sizes_mm")
            .unwrap(),
        &json::parse("[[1,4]]").unwrap()
    );
}

#[test]
fn irrational_cap_wall_frame_is_admitted_with_a_bounded_dyadic_report() {
    let source = rotated_square_prism();
    let chain = classify_model(&source)
        .unwrap()
        .into_iter()
        .find(|chain| chain.class == EdgeClass::C)
        .unwrap();
    let mut selected = request(source.clone());
    selected.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: chain.adjacent_design_faces,
        piece_index: chain.piece_index,
    };
    let EdgeTreatmentOutcome::Accepted {
        model: treated,
        report,
    } = treat_edges(selected)
    else {
        panic!("a diagonal orthogonal cap-wall frame should use the dyadic path")
    };
    let chain = &report.chains[0];
    assert_eq!(chain.accuracy, ConstructionAccuracy::CertifiedApproximation);
    assert_eq!(
        chain.approximation_bound_mm,
        Some(RationalMeasure {
            numerator: 1,
            denominator: 1_000,
        })
    );
    assert!(chain
        .approximation_method
        .as_deref()
        .unwrap()
        .contains("dyadic"));
    let signed_volume = chain.signed_volume_change_mm3.numerator as f64
        / chain.signed_volume_change_mm3.denominator as f64;
    let volume_error = chain
        .signed_volume_error_bound_mm3
        .expect("the report must bound its rounded volume");
    let signed_volume_error = volume_error.numerator as f64 / volume_error.denominator as f64;
    let source_blocks = decoded_blocks(&source);
    let treated_blocks = decoded_blocks(&treated);
    let measured_signed_volume =
        integrated_volume(&treated_blocks) - integrated_volume(&source_blocks);
    assert!(
        (signed_volume - measured_signed_volume).abs() <= signed_volume_error + 2e-8,
        "reported={signed_volume}, integrated={measured_signed_volume}, bound={signed_volume_error}"
    );
    solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&treated)
        .expect("the dyadic result must replay and re-audit");
}

#[test]
fn two_successive_corner_edges_are_refused_without_changing_the_first_treatment() {
    let source = model(-11, 7, 24, 18, 9);
    let cap = design_face_name("stock-op", "cap_end", None);
    let side_a = design_face_name("stock-op", "lateral", Some("a"));
    let side_b = design_face_name("stock-op", "lateral", Some("b"));
    let first_chain = classify_model(&source)
        .unwrap()
        .into_iter()
        .find(|chain| {
            chain.class == EdgeClass::C
                && chain.adjacent_design_faces.contains(&cap)
                && chain.adjacent_design_faces.contains(&side_a)
        })
        .expect("the first top edge borders the first two sketch entities");
    let mut first_request = request(source.clone());
    first_request.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: first_chain.adjacent_design_faces.clone(),
        piece_index: first_chain.piece_index,
    };
    let EdgeTreatmentOutcome::Accepted {
        model: once_treated,
        ..
    } = edge_ops::treat_edges(first_request)
    else {
        panic!("the first isolated cap-edge treatment should be accepted")
    };

    let second_chain = classify_model(&once_treated)
        .expect("the first treated body remains classifiable")
        .into_iter()
        .find(|chain| {
            chain.class == EdgeClass::C
                && chain.adjacent_design_faces.contains(&cap)
                && chain.adjacent_design_faces.contains(&side_b)
        })
        .expect("the neighboring top edge remains a cap-edge crease");
    let mut second_request = request(once_treated.clone());
    second_request.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: second_chain.adjacent_design_faces,
        piece_index: second_chain.piece_index,
    };

    match edge_ops::treat_edges(second_request) {
        EdgeTreatmentOutcome::Refused {
            code: RefusalCode::SizeExceedsLocalLimit,
            details,
            previous_model,
        } => {
            assert!(details
                .explanation
                .contains("exceeds the exact local corner cell"));
            assert_eq!(previous_model.to_string(), once_treated.to_string());
        }
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!(
            "the unsupported multi-block junction needs a stable typed refusal, got {code:?}: {}",
            details.explanation
        ),
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("a second treatment must not silently produce an uncertified junction")
        }
    }
}

#[test]
fn design_vertex_junction_is_a_typed_atomic_refusal() {
    let source = model(-11, 7, 24, 18, 9);
    let mut selected = request(source.clone());
    selected.selection.target = SelectionTarget::Vertex {
        design_vertex: "stock-op/cap_end/corner".into(),
    };

    match edge_ops::treat_edges(selected) {
        EdgeTreatmentOutcome::Refused {
            code:
                RefusalCode::JunctionUnsupported {
                    kind: JunctionKind::UnsupportedCornerGeometry,
                },
            previous_model,
            ..
        } => assert_eq!(previous_model.to_string(), source.to_string()),
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!(
            "a design vertex must expose a junction refusal, got {code:?}: {}",
            details.explanation
        ),
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("an unqualified vertex junction must not be modified")
        }
    }
}

#[test]
fn circular_bore_rims_reach_the_closed_chain_constructor() {
    let source = square_with_circular_through_bore();
    let audit = interchange::audit(&source).expect("the circular bore source is audited");
    assert_eq!(audit.field("status").unwrap().text().unwrap(), "valid");
    let measured_volume = integrated_volume(&decoded_blocks(&source));
    let expected_volume = (40.0_f64.powi(2) - std::f64::consts::PI * 5.0_f64.powi(2)) * 12.0;
    assert!(
        (measured_volume - expected_volume).abs() < 1e-8,
        "stored volume {measured_volume}, analytic volume {expected_volume}"
    );

    let chains = classify_model(&source).expect("both circle rims resolve from lineage");
    let bore_rims = chains
        .iter()
        .filter(|chain| {
            chain.class == EdgeClass::C
                && chain
                    .adjacent_design_faces
                    .iter()
                    .any(|face| face.contains("bore-circle"))
        })
        .collect::<Vec<_>>();
    assert_eq!(bore_rims.len(), 2, "{chains:?}");
    assert!(bore_rims
        .iter()
        .all(|chain| chain.partition_edges.len() > 1));

    let chain = bore_rims[0];
    let mut selected = request(source.clone());
    selected.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: chain.adjacent_design_faces.clone(),
        piece_index: chain.piece_index,
    };
    match edge_ops::treat_edges(selected) {
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!(
            "closed circular rim must reach its native constructor, got {code:?}: {}",
            details.explanation
        ),
        EdgeTreatmentOutcome::Accepted { model, report } => {
            // Pappus/Steiner integration for the removed quarter-section at a
            // circular bore: circumference times area plus 2*pi first moment.
            let r = 0.25_f64;
            let area = r.powi(2) * (1.0 - std::f64::consts::PI / 4.0);
            let moment = r.powi(3) * (5.0 / 6.0 - std::f64::consts::PI / 4.0);
            let removed = 2.0 * std::f64::consts::PI * (5.0 * area + moment);
            let actual = integrated_volume(&decoded_blocks(&model));
            assert!((actual - (expected_volume - removed)).abs() < 1e-8);
            assert_eq!(report.chains[0].class, EdgeClass::C);
            assert_eq!(report.chains[0].accuracy, ConstructionAccuracy::Exact);
            assert!(report.chains[0].knot_closure_size > 0);
        }
    }
}

#[test]
fn vertical_polygon_corner_fillet_and_chamfer_use_the_native_operator() {
    let cases = [
        (model(0, 0, 20, 12, 6), 6.0, false),
        (rotated_square_prism(), 20.0, true),
    ];
    for (source, edge_length, uses_dyadic_contacts) in cases {
        let source_volume = integrated_volume(&decoded_blocks(&source));
        let chains = classify_model(&source)
            .unwrap()
            .into_iter()
            .filter(|chain| chain.class == EdgeClass::V)
            .collect::<Vec<_>>();
        assert_eq!(chains.len(), 4);

        for chain in &chains {
            for (operation, section_area) in [
                (
                    EdgeOperation::Fillet {
                        radius_mm: RationalMeasure {
                            numerator: 1,
                            denominator: 4,
                        },
                    },
                    0.25_f64.powi(2) * (1.0 - std::f64::consts::PI / 4.0),
                ),
                (
                    EdgeOperation::Chamfer {
                        setback_first_mm: RationalMeasure {
                            numerator: 1,
                            denominator: 4,
                        },
                        setback_second_mm: RationalMeasure {
                            numerator: 1,
                            denominator: 4,
                        },
                    },
                    0.25_f64.powi(2) / 2.0,
                ),
            ] {
                let mut selected = request(source.clone());
                selected.selection.target = SelectionTarget::Edge {
                    adjacent_design_faces: chain.adjacent_design_faces.clone(),
                    piece_index: chain.piece_index,
                };
                selected.operation = operation;
                let (treated, report) = match treat_edges(selected) {
                    EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
                    EdgeTreatmentOutcome::Refused { code, details, .. } => {
                        panic!(
                            "vertical corner refused as {code:?}: {}",
                            details.explanation
                        )
                    }
                };
                assert_eq!(report.chains[0].class, EdgeClass::V);
                assert_eq!(
                    report.chains[0].accuracy,
                    if uses_dyadic_contacts {
                        ConstructionAccuracy::CertifiedApproximation
                    } else {
                        ConstructionAccuracy::Exact
                    }
                );
                assert_eq!(
                    report.chains[0].approximation_bound_mm.is_some(),
                    uses_dyadic_contacts
                );
                let measured_change = integrated_volume(&decoded_blocks(&treated)) - source_volume;
                let ideal_change = -edge_length * section_area;
                let dyadic_volume_bound = if uses_dyadic_contacts {
                    // Each transverse contact point is within APPROX/4 per
                    // coordinate; in this planar section its Euclidean
                    // displacement is at most sqrt(2) times that value.
                    let axis_error_mm = 2.0_f64.sqrt() * 0.001 / 4.0;
                    edge_length * section_area * ((1.0 + axis_error_mm / 0.25).powi(2) - 1.0)
                } else {
                    0.0
                };
                assert!(
                    (measured_change - ideal_change).abs() <= dyadic_volume_bound + 2e-8,
                    "measured={measured_change}, ideal={ideal_change}, bound={dyadic_volume_bound}"
                );
                let reported = report.chains[0].signed_volume_change_mm3;
                let reported = reported.numerator as f64 / reported.denominator as f64;
                let error = report.chains[0]
                    .signed_volume_error_bound_mm3
                    .expect("the swept section volume must carry a bound");
                let error = error.numerator as f64 / error.denominator as f64;
                assert!((reported - measured_change).abs() <= error + 2e-8);
                solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&treated)
                    .expect("vertical treatment history must replay and audit");
            }
        }
    }
}

#[test]
fn analysis_mode_is_a_typed_atomic_refusal() {
    let source = model(0, 0, 20, 12, 6);
    let chain = classify_model(&source)
        .unwrap()
        .into_iter()
        .find(|chain| chain.class == EdgeClass::C)
        .unwrap();
    let mut request = request(source.clone());
    request.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: chain.adjacent_design_faces,
        piece_index: chain.piece_index,
    };
    request.regularity = RegularityMode::Analysis;
    match treat_edges(request) {
        EdgeTreatmentOutcome::Refused {
            code,
            previous_model,
            ..
        } => {
            assert_eq!(code, RefusalCode::AnalysisModeUnavailable);
            assert_eq!(previous_model, source);
        }
        _ => panic!("analysis mode has no qualification for collapsed tiles"),
    }
}

#[test]
fn over_limit_request_reports_chain_and_measured_size_without_mutation() {
    let source = model(0, 0, 20, 12, 6);
    let chain = classify_model(&source)
        .unwrap()
        .into_iter()
        .find(|chain| chain.class == EdgeClass::C)
        .unwrap();
    let mut request = request(source.clone());
    request.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: chain.adjacent_design_faces,
        piece_index: chain.piece_index,
    };
    request.operation = EdgeOperation::Chamfer {
        setback_first_mm: RationalMeasure {
            numerator: 20,
            denominator: 1,
        },
        setback_second_mm: RationalMeasure {
            numerator: 20,
            denominator: 1,
        },
    };
    match treat_edges(request) {
        EdgeTreatmentOutcome::Refused {
            code,
            details,
            previous_model,
        } => {
            assert_eq!(code, RefusalCode::SizeExceedsLocalLimit);
            assert_eq!(details.crease_chains.len(), 1);
            let measured = details.measured_quantity.unwrap();
            assert_eq!(measured.name, "requested setback");
            assert_eq!(measured.value.numerator, 20);
            assert_eq!(previous_model, source);
        }
        _ => panic!("a setback larger than the prism section must be refused"),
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

#[test]
fn complete_rectangular_perimeter_is_one_replayable_chamfer() {
    for (x, y, w, h, depth, role) in [
        (0, 0, 40, 40, 12, "cap_end"),
        (11, -7, 26, 34, 8, "cap_start"),
    ] {
        let baseline = model(x, y, w, h, depth);
        let mut req = request(baseline.clone());
        req.selection.target = SelectionTarget::Face {
            design_face: design_face_name("stock-op", role, None),
        };
        let chamfer = |n| {
            let r = RationalMeasure {
                numerator: n,
                denominator: 1,
            };
            EdgeOperation::Chamfer {
                setback_first_mm: r,
                setback_second_mm: r,
            }
        };
        req.operation = chamfer(2);
        let EdgeTreatmentOutcome::Accepted {
            model: updated,
            report,
        } = treat_edges(req.clone())
        else {
            panic!("complete perimeter refused: {:?}", treat_edges(req.clone()))
        };
        assert_eq!(report.chains.len(), 4);
        let volume = integrated_volume(&decoded_blocks(&updated));
        let expected = f64::from(w * h * depth) - f64::from(w + h) * 4.0 + 32.0 / 3.0;
        assert!((volume - expected).abs() < 1e-7, "{volume} != {expected}");
        let geometry =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&updated)
                .unwrap();
        let rows = geometry.field("design_faces").unwrap().items().unwrap();
        assert!(rows.iter().all(|row| row.field("lineage").is_ok()));
        assert_eq!(
            rows.iter()
                .filter(
                    |row| row.field("lineage").unwrap().field("role").unwrap().text()
                        == Ok("treatment")
                )
                .count(),
            4
        );
        let opposite = if role == "cap_end" {
            "cap_start"
        } else {
            "cap_end"
        };
        let opposite = design_face_name("stock-op", opposite, None);
        assert_eq!(
            classify_model(&updated)
                .unwrap()
                .iter()
                .filter(|c| c.class == EdgeClass::C && c.adjacent_design_faces.contains(&opposite))
                .count(),
            4
        );
        req.operation = chamfer(i128::from(depth));
        assert!(
            matches!(treat_edges(req),EdgeTreatmentOutcome::Refused{code:RefusalCode::SizeExceedsLocalLimit,previous_model,..} if previous_model==baseline)
        );
    }
}

#[test]
fn complete_rectangular_perimeter_fillet_has_four_round_mitres() {
    for (x, y, w, h, depth, role, n, d) in [
        (0, 0, 40, 40, 12, "cap_end", 2, 1),
        (11, -7, 26, 34, 8, "cap_start", 3, 2),
    ] {
        let baseline = model(x, y, w, h, depth);
        let mut req = request(baseline.clone());
        req.selection.target = SelectionTarget::Face {
            design_face: design_face_name("stock-op", role, None),
        };
        let fillet = |n, d| EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: n,
                denominator: d,
            },
        };
        req.operation = fillet(n, d);
        let (updated, report) = match treat_edges(req.clone()) {
            EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
            refusal => panic!("complete fillet refused: {refusal:?}"),
        };
        let radius = n as f64 / d as f64;
        let pi = std::f64::consts::PI;
        let volume0 = f64::from(w * h * depth);
        let lost = 2. * f64::from(w + h) * radius.powi(2) * (1. - pi / 4.)
            - 4. * radius.powi(3) * (5. / 3. - pi / 2.);
        let volume = integrated_volume(&decoded_blocks(&updated));
        assert!(
            (volume - (volume0 - lost)).abs() < 1e-7,
            "{volume} != {}",
            volume0 - lost
        );
        let m = |m: RationalMeasure| m.numerator as f64 / m.denominator as f64;
        let mut delta = 0.;
        let mut error = 0.;
        assert_eq!(report.chains.len(), 4);
        for chain in &report.chains {
            assert_eq!(chain.singular_sets.len(), 1);
            assert_eq!(
                chain.singular_sets[0].parameter_equation,
                if role == "cap_end" { "w=1" } else { "w=0" }
            );
            delta += m(chain.signed_volume_change_mm3);
            error += m(chain.signed_volume_error_bound_mm3.unwrap());
        }
        assert!((delta + lost).abs() <= error + 1e-12);
        let replayed =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&updated)
                .unwrap();
        assert_eq!(replayed.field("blocks"), updated.field("blocks"));
        req.operation = fillet(i128::from(depth), 1);
        assert!(
            matches!(treat_edges(req),EdgeTreatmentOutcome::Refused{code:RefusalCode::SizeExceedsLocalLimit,previous_model,..} if previous_model==baseline)
        );
    }
}

#[test]
fn opposite_rectangular_rims_keep_prior_band_and_replay_both_edits() {
    let size = |n, d| RationalMeasure {
        numerator: n,
        denominator: d,
    };
    let chamfer = |s| EdgeOperation::Chamfer {
        setback_first_mm: s,
        setback_second_mm: s,
    };
    let fillet = |s| EdgeOperation::Fillet { radius_mm: s };
    for (first_role, first, second) in [
        ("cap_end", fillet(size(3, 2)), chamfer(size(2, 1))),
        ("cap_start", chamfer(size(2, 1)), fillet(size(3, 2))),
    ] {
        let baseline = model(11, -7, 26, 34, 8);
        let mut req = request(baseline);
        let target = |role| SelectionTarget::Face {
            design_face: design_face_name("stock-op", role, None),
        };
        req.selection.target = target(first_role);
        req.operation = first.clone();
        let EdgeTreatmentOutcome::Accepted { model: mid, .. } = treat_edges(req.clone()) else {
            panic!("first rim refused")
        };
        let preserved = decoded_blocks(&mid)[1].clone();
        let lineage = |model: &Json| {
            model
                .field("design_faces")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .filter(|row| row.field("block").unwrap().text() == Ok(preserved.id.as_str()))
                .cloned()
                .collect::<Vec<_>>()
        };
        let mut prev = lineage(&mid);
        req.operand = mid.clone();
        req.selection.target = target(if first_role == "cap_end" {
            "cap_start"
        } else {
            "cap_end"
        });
        req.operation = second;
        let (next, report) = match treat_edges(req.clone()) {
            EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
            other => panic!("opposite rim refused: {other:?}"),
        };
        let blocks = decoded_blocks(&next);
        assert_eq!(blocks.len(), 3);
        assert!(blocks.contains(&preserved));
        let mut retained = lineage(&next);
        prev.sort_by_key(|r| r.to_string());
        retained.sort_by_key(|r| r.to_string());
        assert_eq!(prev, retained);
        assert!(report
            .chains
            .iter()
            .all(|c| !c.affected_blocks.contains(&preserved.id)));
        let pi = std::f64::consts::PI;
        let radius = 1.5_f64;
        let round_loss = 2. * (26. + 34.) * radius.powi(2) * (1. - pi / 4.)
            - 4. * radius.powi(3) * (5. / 3. - pi / 2.);
        let bevel_loss = (26. + 34.) * 4. - 32. / 3.;
        assert!(
            (integrated_volume(&blocks) - (26. * 34. * 8. - round_loss - bevel_loss)).abs() < 1e-7
        );
        let replayed =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&next).unwrap();
        assert_eq!(next.field("blocks"), replayed.field("blocks"));
        req.operation = if matches!(first, EdgeOperation::Fillet { .. }) {
            chamfer(size(13, 2))
        } else {
            fillet(size(6, 1))
        };
        assert!(
            matches!(treat_edges(req),EdgeTreatmentOutcome::Refused{code:RefusalCode::SizeExceedsLocalLimit,previous_model,..} if previous_model==mid)
        );
    }
}

#[test]
fn single_opposite_edge_refines_an_existing_round_band_and_replays() {
    let source = model(0, 0, 40, 40, 12);
    let mut first = request(source);
    first.operation = EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: 2,
            denominator: 1,
        },
    };
    let EdgeTreatmentOutcome::Accepted { model: rounded, .. } = treat_edges(first) else {
        panic!("first complete rim refused");
    };
    let bottom = design_face_name("stock-op", "cap_start", None);
    let wall = design_face_name("stock-op", "lateral", Some("a"));
    let chain = classify_model(&rounded)
        .unwrap()
        .into_iter()
        .find(|c| {
            c.adjacent_design_faces.contains(&bottom) && c.adjacent_design_faces.contains(&wall)
        })
        .unwrap();
    let mut second = request(rounded.clone());
    second.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: chain.adjacent_design_faces,
        piece_index: chain.piece_index,
    };
    let setback = RationalMeasure {
        numerator: 1,
        denominator: 4,
    };
    let before = integrated_volume(&decoded_blocks(&rounded));
    for (operation, section) in [
        (
            EdgeOperation::Fillet { radius_mm: setback },
            1. - std::f64::consts::PI / 4.,
        ),
        (
            EdgeOperation::Chamfer {
                setback_first_mm: setback,
                setback_second_mm: setback,
            },
            0.5,
        ),
    ] {
        second.operation = operation;
        let (body, report) = match treat_edges(second.clone()) {
            EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
            refused => panic!("second edge treatment: {refused:?}"),
        };
        let audit = solidcraft_trivariate::complex_audit::audit_native_model(&body).unwrap();
        let singular = audit
            .blocks
            .iter()
            .filter_map(|b| b.rectangular_band_singularity.as_ref())
            .collect::<Vec<_>>();
        assert_eq!(singular.len(), 2);
        assert!(singular.iter().all(|side| report.chains[0]
            .singular_sets
            .iter()
            .any(|set| set.block_id == side.block)));
        let v = integrated_volume(&decoded_blocks(&body));
        assert!((before - v - 40. * 0.25_f64.powi(2) * section).abs() < 1e-7);
        let replayed =
            solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&body).unwrap();
        assert_eq!(replayed.field("blocks"), body.field("blocks"));
    }
}

#[test]
fn spline_cut_replays_on_the_previously_rounded_stock() {
    use solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry;
    use solidcraft_trivariate::face_profile_extrusion::{
        apply_treated_stock_cut, FaceProfileExtrusion,
    };
    let EdgeTreatmentOutcome::Accepted { model: rounded, .. } =
        treat_edges(request(model(0, 0, 40, 40, 12)))
    else {
        panic!("source cap fillet was refused");
    };
    let sketch = FaceProfileExtrusion {
        spans: [
            [[12., 21.], [14., 26.], [26., 28.], [28., 23.]],
            [[28., 23.], [30., 20.], [27., 14.], [22., 13.]],
            [[22., 13.], [17., 12.], [11., 18.], [12., 21.]],
        ]
        .into_iter()
        .map(|span| span.map(|[x, y]| [x, y, 1.]).to_vec())
        .collect(),
        bounds: [[0., 40.], [0., 40.]],
        thickness: 12.,
        depth: 20.,
        operation: "cut".into(),
        frame: [[0., 0., 12.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        tolerance: 1e-6,
    };
    let ids = vec!["loop-spline".to_owned(); 3];
    let cut = apply_treated_stock_cut(&rounded, &sketch, "new-cut", &ids).unwrap();
    let ops = |m: &Json| {
        m.field("solidcraft_operand")
            .unwrap()
            .field("operations")
            .unwrap()
            .items()
            .unwrap()
            .to_vec()
    };
    let history = ops(&cut);
    assert_eq!(&history[..1], ops(&rounded));
    assert_eq!(history.len(), 2);
    assert_eq!(
        history[1]
            .field("profile")
            .unwrap()
            .field("depth_mm")
            .unwrap()
            .number::<f64>(),
        Ok(20.0)
    );
    let mut outer = request(cut.clone());
    let walls = ["a", "b", "c", "d"].map(|s| design_face_name("stock-op", "lateral", Some(s)));
    let bottom = design_face_name("stock-op", "cap_start", None);
    outer.selection.target = SelectionTarget::OuterCapEdges {
        design_face: bottom.clone(),
        lateral_faces: walls.clone(),
    };
    let size = RationalMeasure {
        numerator: 1,
        denominator: 2,
    };
    outer.operation = EdgeOperation::Chamfer {
        setback_first_mm: size,
        setback_second_mm: size,
    };
    let (result, report) = match treat_edges(outer.clone()) {
        EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!("{code:?}: {details:?}"),
    };
    assert_eq!(report.chains.len(), 4);
    let events = ops(&result);
    assert_eq!(events.len(), 3);
    assert_eq!(&events[..2], &history);
    assert_eq!(
        events[2]
            .field("selection")
            .unwrap()
            .field("kind")
            .unwrap()
            .text(),
        Ok("outer_cap_edges")
    );
    let direct = if let EdgeTreatmentOutcome::Accepted { model, .. } =
        treat_edges(EdgeTreatmentRequest {
            operand: rounded.clone(),
            selection: EdgeTreatmentSelection {
                target: SelectionTarget::Face {
                    design_face: bottom.clone(),
                },
                include_tangent_chain: None,
            },
            ..outer.clone()
        }) {
        model
    } else {
        panic!("direct rim refused")
    };
    let reference = apply_treated_stock_cut(&direct, &sketch, "new-cut", &ids).unwrap();
    assert_eq!(reference.field("blocks"), result.field("blocks"));
    assert_eq!(
        reference.field("design_faces"),
        result.field("design_faces")
    );
    assert_eq!(
        audited_operand_geometry(&result).unwrap().field("blocks"),
        result.field("blocks")
    );
    let mut round = outer.clone();
    round.operation = EdgeOperation::Fillet { radius_mm: size };
    let (second_round, proof) = match treat_edges(round) {
        EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
        EdgeTreatmentOutcome::Refused { code, details, .. } => panic!("{code:?}: {details:?}"),
    };
    let blocks = decoded_blocks(&second_round);
    for chain in &proof.chains {
        assert!(!chain.singular_sets.is_empty());
        for singular in &chain.singular_sets {
            assert!(blocks.iter().any(|b| b.id == singular.block_id));
        }
    }
    let mut overlap = outer.clone();
    // Keep positive separation from the upper fillet while reaching inside
    // the planar control hull of the stored spline.
    let large = RationalMeasure {
        numerator: 375,
        denominator: 32,
    };
    overlap.operation = EdgeOperation::Chamfer {
        setback_first_mm: large,
        setback_second_mm: large,
    };
    match treat_edges(overlap) {
        EdgeTreatmentOutcome::Refused {
            code,
            previous_model,
            ..
        } => {
            assert_eq!(code, RefusalCode::InteractionWithFeature);
            assert_eq!(previous_model, cut);
        }
        EdgeTreatmentOutcome::Accepted { .. } => {
            panic!("a rim intersecting the through-cut was accepted")
        }
    }
    let mut invalid = walls;
    invalid[1] = design_face_name("new-cut", "through_wall", Some("loop-spline"));
    outer.selection.target = SelectionTarget::OuterCapEdges {
        design_face: bottom,
        lateral_faces: invalid,
    };
    assert!(
        matches!(treat_edges(outer),EdgeTreatmentOutcome::Refused {code:RefusalCode::HostIdentificationFailed,previous_model,..} if previous_model==cut)
    );
    let decoded = json::parse(&cut.to_string()).unwrap();
    assert_eq!(
        audited_operand_geometry(&decoded).unwrap().field("blocks"),
        cut.field("blocks")
    );
    let mut tampered = cut.clone();
    if let Json::Object(fields) = &mut tampered {
        fields.insert("blocks".into(), rounded.field("blocks").unwrap().clone());
    }
    assert!(audited_operand_geometry(&tampered).is_err());
    assert!(apply_treated_stock_cut(&rounded, &sketch, "stock-op", &ids).is_err());
}
