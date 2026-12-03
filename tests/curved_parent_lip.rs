#[path = "references/multiblock_volume.rs"]
mod volume_oracle;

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
    let EdgeTreatmentOutcome::Accepted { model, report } = (match treat_edges(request.clone()) {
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
    let projection = HostProjection::from_operand(&model).unwrap();
    let keys: std::collections::BTreeSet<_> = projection.edge_targets.iter().flatten().collect();
    let rim_key = |role| {
        let mut pair = [
            design_face_name("stock-op", role, None),
            design_face_name("F2/cut", "through_wall", Some("s1")),
        ];
        pair.sort();
        (pair, 0)
    };
    let top = rim_key("cap_end");
    let bottom = rim_key("cap_start");
    let mut expected = std::collections::BTreeSet::from([top.clone(), bottom.clone()]);
    for side in 0..4 {
        let mut pair = [
            design_face_name("stock-op", "cap_start", None),
            design_face_name("stock-op", "lateral", Some(&format!("outer-{side}"))),
        ];
        pair.sort();
        expected.insert((pair, 0));
    }
    assert_eq!(
        keys.into_iter()
            .cloned()
            .collect::<std::collections::BTreeSet<_>>(),
        expected
    );
    let (pair, piece) = &top;
    let mut resize = request;
    resize.operand = model;
    resize.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: pair.clone(),
        piece_index: *piece,
    };
    for radius in [1, 2] {
        resize.operation = EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: radius,
                denominator: 1,
            },
        };
        match treat_edges(resize.clone()) {
            EdgeTreatmentOutcome::Accepted { model, report } => {
                let restored = audit_operand(&model).unwrap();
                assert_eq!(model.field("source_model").unwrap(), &source);
                assert_eq!(
                    restored
                        .parents
                        .iter()
                        .map(|p| p.id.clone())
                        .collect::<std::collections::BTreeSet<_>>(),
                    ids
                );
                resize.operand = if radius == 1 {
                    let mut lower = resize.clone();
                    lower.operand = model.clone();
                    lower.selection.target = SelectionTarget::Edge {
                        adjacent_design_faces: bottom.0.clone(),
                        piece_index: bottom.1,
                    };
                    check_lower_edits(lower, &restored, &report.chains[0].affected_blocks, &source)
                } else {
                    // Replacing the first edit must retain the later bottom fillet.
                    let before = solidcraft_trivariate::nurbs_body::NurbsBody::from_json(
                        resize.operand.field("body").unwrap(),
                    )
                    .unwrap();
                    for parent in &before.parents {
                        if !report.chains[0].affected_blocks.contains(&parent.id) {
                            assert_eq!(restored.parent(&parent.id).unwrap(), parent);
                        }
                    }
                    assert_eq!(model.field("operations").unwrap().items().unwrap().len(), 2);
                    model
                };
            }
            EdgeTreatmentOutcome::Refused { code, details, .. } => {
                panic!("resize to {radius} mm: {code:?} {details:?}")
            }
        }
    }
    assert!(projection
        .export_step()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
}

fn check_lower_edits(
    mut lower: EdgeTreatmentRequest,
    restored: &solidcraft_trivariate::nurbs_body::NurbsBody,
    top_blocks: &[String],
    source: &Json,
) -> Json {
    let ids = restored
        .parents
        .iter()
        .map(|p| p.id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    let top_parents: Vec<_> = restored
        .parents
        .iter()
        .filter(|p| top_blocks.contains(&p.id))
        .collect();
    assert!(!top_parents.is_empty());
    let scalar = |r: RationalMeasure| {
        num_rational::BigRational::new(r.numerator.into(), r.denominator.into())
    };
    let mut previous_delta = scalar(RationalMeasure {
        numerator: 0,
        denominator: 1,
    });
    for radius in [1, 2] {
        lower.operation = EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: radius,
                denominator: 1,
            },
        };
        let (state, report) = match treat_edges(lower.clone()) {
            EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
            EdgeTreatmentOutcome::Refused { code, details, .. } => {
                panic!("bottom rim at {radius} mm: {code:?} {details:?}")
            }
        };
        let replayed = audit_operand(&state).unwrap();
        let all_ids = replayed
            .parents
            .iter()
            .map(|p| p.id.clone())
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(all_ids, ids);
        assert_eq!(state.field("operations").unwrap().items().unwrap().len(), 2);
        for upper in &top_parents {
            assert_eq!(
                replayed.parents.iter().find(|p| p.id == upper.id),
                Some(*upper)
            );
        }
        let delta = report.chains[0].signed_volume_change_mm3;
        assert!(delta.numerator < 0);
        // Replacement returns the incremental loss from the old radius.
        let mut only_lower = lower.clone();
        only_lower.operand = source.clone();
        let direct = match treat_edges(only_lower) {
            EdgeTreatmentOutcome::Accepted { report, .. } => {
                report.chains[0].signed_volume_change_mm3
            }
            EdgeTreatmentOutcome::Refused { code, details, .. } => {
                panic!("{code:?} {details:?}")
            }
        };
        assert_eq!(scalar(delta) + previous_delta, scalar(direct));
        previous_delta = scalar(direct);
        lower.operand = state;
    }
    lower.operand
}

#[test]
fn lower_chamfer_on_an_upper_filleted_spline_replays_and_replaces_a_fillet() {
    fn apply(request: &EdgeTreatmentRequest) -> (Json, ConstructionReport) {
        match treat_edges(request.clone()) {
            EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
            EdgeTreatmentOutcome::Refused { code, details, .. } => panic!("{code:?} {details:?}"),
        }
    }

    let source = parse(include_str!(
        "regressions/rounded_stock_cut_lip/rounded-spline-stock.json"
    ))
    .unwrap();
    let mm = RationalMeasure {
        numerator: 1,
        denominator: 1,
    };
    let fillet = EdgeOperation::Fillet { radius_mm: mm };
    let chamfer = EdgeOperation::Chamfer {
        setback_first_mm: mm,
        setback_second_mm: mm,
    };
    let rim = |role| EdgeTreatmentSelection {
        target: SelectionTarget::Edge {
            adjacent_design_faces: [
                design_face_name("stock-op", role, None),
                design_face_name("F2/cut", "through_wall", Some("s1")),
            ],
            piece_index: 0,
        },
        include_tangent_chain: Some(false),
    };
    let mut request = EdgeTreatmentRequest {
        operand: source,
        selection: rim("cap_end"),
        operation: fillet,
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    };
    let (upper, upper_report) = apply(&request);
    let upper_body = audit_operand(&upper).unwrap();
    request.operand = upper;
    request.selection = rim("cap_start");
    request.operation = chamfer;
    let (direct, direct_report) = apply(&request);
    let chamfer_body = audit_operand(&direct).unwrap();
    assert_eq!(upper_body.parents.len(), chamfer_body.parents.len());
    for parent in &upper_body.parents {
        let after = chamfer_body.parent(&parent.id).unwrap();
        if upper_report.chains[0].affected_blocks.contains(&parent.id) {
            assert_eq!(parent, after);
        }
    }
    let chain = &direct_report.chains[0];
    let real = |r: RationalMeasure| r.numerator as f64 / r.denominator as f64;
    // Green area integral on the two stored polynomial contour loops,
    // integrated over the linear meridian of the 1 mm chamfer.
    let oracle_loss = 23.875_523_661_684_332;
    assert!(
        (real(chain.signed_volume_change_mm3) + oracle_loss).abs()
            <= real(chain.signed_volume_error_bound_mm3.unwrap()) + 1e-12
    );

    request.operation = fillet;
    let (lower_fillet, fillet_report) = apply(&request);
    request.operand = lower_fillet;
    request.operation = chamfer;
    let (replacement, replacement_report) = apply(&request);
    assert_eq!(
        replacement
            .field("operations")
            .unwrap()
            .items()
            .unwrap()
            .len(),
        2
    );
    assert_eq!(replacement, direct);
    assert_eq!(audit_operand(&replacement).unwrap(), chamfer_body);
    let scalar = |r: RationalMeasure| {
        num_rational::BigRational::new(r.numerator.into(), r.denominator.into())
    };
    assert_eq!(
        scalar(replacement_report.chains[0].signed_volume_change_mm3)
            + scalar(fillet_report.chains[0].signed_volume_change_mm3),
        scalar(chain.signed_volume_change_mm3)
    );
}

#[test]
fn exterior_bottom_edge_after_two_spline_treatments_preserves_both_rims() {
    use solidcraft_trivariate::{incidence::Orientation, nurbs_interface::VolumeInterface};
    let source = parse(include_str!(
        "regressions/rounded_stock_cut_lip/rounded-spline-stock.json"
    ))
    .unwrap();
    let mm = RationalMeasure {
        numerator: 1,
        denominator: 1,
    };
    let fillet = EdgeOperation::Fillet { radius_mm: mm };
    let chamfer = EdgeOperation::Chamfer {
        setback_first_mm: mm,
        setback_second_mm: mm,
    };
    let hole = design_face_name("F2/cut", "through_wall", Some("s1"));
    let wall = design_face_name("stock-op", "lateral", Some("outer-0"));
    let edit = |operand: Json, cap, wall: &str, operation| {
        let request = EdgeTreatmentRequest {
            operand,
            operation,
            selection: EdgeTreatmentSelection {
                target: SelectionTarget::Edge {
                    adjacent_design_faces: [
                        design_face_name("stock-op", cap, None),
                        wall.to_owned(),
                    ],
                    piece_index: 0,
                },
                include_tangent_chain: None,
            },
            regularity: RegularityMode::Geometric,
            approximation_override_mm: None,
        };
        match treat_edges(request) {
            EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
            EdgeTreatmentOutcome::Refused { code, details, .. } => panic!("{code:?} {details:?}"),
        }
    };
    let (upper, _) = edit(source, "cap_end", &hole, fillet);
    let (mut current, _) = edit(upper, "cap_start", &hole, chamfer);
    let start = audit_operand(&current).unwrap();
    let stored_volume = |body: &solidcraft_trivariate::nurbs_body::NurbsBody| {
        let view = body.conforming_view().unwrap();
        let (volume, minimum_jacobian) = volume_oracle::integrate(&view, 24);
        assert!(minimum_jacobian > 0.0);
        volume
    };
    let original_volume = stored_volume(&start);
    let protected: Vec<_> = start
        .boundary_regions
        .iter()
        .filter(|r| r.lineage.field("role").and_then(Json::text) == Ok("treatment"))
        .collect();
    assert!(protected
        .iter()
        .any(|r| r.lineage.field("operation_id").and_then(Json::text) == Ok("edge-treatment-2")));
    assert!(protected
        .iter()
        .any(|r| r.lineage.field("operation_id").and_then(Json::text) == Ok("edge-treatment-3")));

    // The chosen 40 mm exterior edge has perpendicular, untreated end faces.
    let mut previous_loss = 0.0;
    let fillet2 = EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: 2,
            denominator: 1,
        },
    };
    let unit_fillet_loss = 40.0 * (1.0 - std::f64::consts::FRAC_PI_4);
    for (operation, loss) in [
        (chamfer, 20.0),
        (fillet, unit_fillet_loss),
        (fillet2, 4.0 * unit_fillet_loss),
    ] {
        let (result, report) = edit(current, "cap_start", &wall, operation);
        let final_body = audit_operand(&result).unwrap();
        assert_eq!(
            result.field("operations").unwrap().items().unwrap().len(),
            3
        );
        assert_eq!(final_body.parents.len(), start.parents.len());
        for parent in &start.parents {
            final_body.parent(&parent.id).unwrap();
        }
        for r in &protected {
            let after = final_body
                .boundary_regions
                .iter()
                .find(|other| {
                    other.lineage == r.lineage
                        && other.region.parent_id == r.region.parent_id
                        && other.region.axis == r.region.axis
                        && other.region.upper == r.region.upper
                        && other.region.domain == r.region.domain
                })
                .expect("missing protected treatment trace");
            VolumeInterface {
                first: r.region.clone(),
                second: after.region.clone(),
                orientation: Orientation {
                    swap: false,
                    flip_first: false,
                    flip_second: false,
                },
            }
            .compare(
                start.parent(&r.region.parent_id).unwrap(),
                final_body.parent(&r.region.parent_id).unwrap(),
            )
            .expect("an earlier treatment changed");
        }
        let actual_loss = original_volume - stored_volume(&final_body);
        assert!(
            (actual_loss - loss).abs() <= 2e-8,
            "stored loss {actual_loss}; expected {loss}"
        );
        let chain = &report.chains[0];
        let number = |r: RationalMeasure| r.numerator as f64 / r.denominator as f64;
        let error = chain
            .signed_volume_error_bound_mm3
            .map(number)
            .unwrap_or(0.0);
        assert!(
            (number(chain.signed_volume_change_mm3) + loss - previous_loss).abs() <= error + 1e-12
        );
        current = result;
        previous_loss = loss;
    }
}
