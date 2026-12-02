//! Public multilayer edits and exact refusals at an uncoupled pocket floor.
use super::*;
use solidcraft_trivariate::{
    nurbs_fold_edit::edit_canonical_fold,
    nurbs_interface::{BoundaryRegion, InterfaceError},
};

fn edge_of_operation(edge: &EmbeddedDesignEdge, operation: &str) -> bool {
    edge.adjacent_design_faces.iter().all(|face| {
        json::parse(face).unwrap().items().unwrap()[0]
            .text()
            .unwrap()
            == operation
    })
}

/// These named recipes extrude along world z. Include every distinct stored
/// axial knot, so merging source layers into one parent cannot hide an extra
/// active segment below the pocket floor.
fn edge_levels(body: &NurbsBody, edge: &EmbeddedDesignEdge) -> BTreeSet<Q> {
    edge.segments
        .iter()
        .flat_map(|fold| {
            let parent = body.parent(&fold.parent_id).unwrap();
            let domain = parent.domain().unwrap();
            let mut parameter = domain.map(|v| v[0]);
            parameter[fold.crease_axis] = fold.crease;
            parameter[fold.outer_axis] = domain[fold.outer_axis][usize::from(fold.outer_upper)];
            parent.knots[fold.axial_axis]
                .iter()
                .map(|w| {
                    parameter[fold.axial_axis] = *w;
                    parent.evaluate(parameter).unwrap().point[2].clone()
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

fn assert_uncoupled_floor_refusal(
    model: &Json,
    current: &NurbsBody,
    edge: &EmbeddedDesignEdge,
    floor: &Q,
    radius: &Q,
) -> usize {
    let operation = EdgeOperation::Fillet {
        radius_mm: measure(radius),
    };
    let mut local = current.clone();
    let affected = edge
        .segments
        .iter()
        .map(|fold| fold.parent_id.clone())
        .collect::<BTreeSet<_>>();
    for fold in &edge.segments {
        let parent = current.parent(&fold.parent_id).unwrap();
        let edit = edit_canonical_fold(parent, operation).unwrap();
        assert!(edit.material_added);
        assert_eq!(edit.parent.id, parent.id);
        let index = local
            .parents
            .iter()
            .position(|p| p.id == parent.id)
            .unwrap();
        local.parents[index] = edit.parent;
    }
    let mut changed_floor_traces = 0;
    for link in &local.interfaces {
        if !affected.contains(&link.first.parent_id) && !affected.contains(&link.second.parent_id) {
            continue;
        }
        match link.compare(
            local.parent(&link.first.parent_id).unwrap(),
            local.parent(&link.second.parent_id).unwrap(),
        ) {
            Ok(_) => {}
            Err(InterfaceError::TraceMismatch { .. }) => {
                let changed = if affected.contains(&link.first.parent_id) {
                    &link.first
                } else {
                    &link.second
                };
                assert_eq!(changed.axis, 2, "unrelated lateral trace changed");
                assert!(!changed.upper, "the mismatch must be at the pocket floor");
                let parent = current.parent(&changed.parent_id).unwrap();
                let point = parent
                    .evaluate(parent.domain().unwrap().map(|d| d[0]))
                    .unwrap()
                    .point;
                assert_eq!(&point[2], floor);
                changed_floor_traces += 1;
            }
            Err(other) => panic!("the local map has a different interface failure: {other:?}"),
        }
    }
    assert!(changed_floor_traces > 0);
    let saved = model.to_string();
    match edge_ops::treat_edges(request(model, edge, operation)) {
        EdgeTreatmentOutcome::Refused {
            code,
            details,
            previous_model,
        } => {
            assert_eq!(code, RefusalCode::InteractionWithFeature);
            assert!(details.explanation.contains("cannot preserve interface"));
            assert_eq!(previous_model.to_string(), saved);
        }
        _ => panic!("a pocket fillet changed its internal floor trace without a termination"),
    }
    assert_eq!(model.to_string(), saved);
    changed_floor_traces
}

fn pocket_parameters(recipe: &Json) -> (&str, &str, Q, Q) {
    let stock_operation = recipe.field("base_operation_id").unwrap().text().unwrap();
    let depth = q(recipe.field("height_mm").unwrap().number().unwrap(), 1);
    let pocket = recipe
        .field("operations")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .find(|op| {
            op.field("z_interval_mm").unwrap().items().unwrap()[0]
                .number::<i64>()
                .unwrap()
                > 0
        })
        .unwrap();
    let pocket_operation = pocket.field("operation_id").unwrap().text().unwrap();
    let floor = q(
        pocket.field("z_interval_mm").unwrap().items().unwrap()[0]
            .number()
            .unwrap(),
        1,
    );
    (stock_operation, pocket_operation, depth, floor)
}

fn verify_edge_intervals<'a>(
    baseline: &'a NurbsBody,
    stock_operation: &str,
    pocket_operation: &str,
    depth: &Q,
    floor: &Q,
) -> (&'a EmbeddedDesignEdge, &'a EmbeddedDesignEdge) {
    let stock_edges = baseline
        .embedded_edges
        .iter()
        .filter(|e| edge_of_operation(e, stock_operation))
        .collect::<Vec<_>>();
    let pocket_edges = baseline
        .embedded_edges
        .iter()
        .filter(|e| edge_of_operation(e, pocket_operation))
        .collect::<Vec<_>>();
    assert_eq!(stock_edges.len(), 4);
    assert_eq!(pocket_edges.len(), 4);
    for edge in &stock_edges {
        assert_eq!(
            edge_levels(&baseline, edge),
            BTreeSet::from([Q::zero(), floor.clone(), depth.clone()])
        );
        assert_eq!(&height(baseline, edge), depth);
    }
    for edge in &pocket_edges {
        assert_eq!(
            edge_levels(&baseline, edge),
            BTreeSet::from([floor.clone(), depth.clone()])
        );
        assert_eq!(height(baseline, edge), depth - floor);
    }
    let outer = stock_edges[0];
    let inner = pocket_edges[0];
    let (a, b, sweep) = edge_frame(&baseline, outer);
    assert!(dot(&cross(&a, &b), &sweep) > Q::zero());
    let (a, b, sweep) = edge_frame(&baseline, inner);
    assert!(dot(&cross(&a, &b), &sweep) < Q::zero());
    (outer, inner)
}

fn assert_floor_parents_unchanged(source: &Json, after: &NurbsBody) {
    let source_body = NurbsBody::from_legacy(source).unwrap();
    let floor_parents = source_body
        .boundary_regions
        .iter()
        .filter(|face| {
            face.lineage.field("role").ok().and_then(|v| v.text().ok()) == Some("pocket_floor")
        })
        .map(|face| face.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    assert!(!floor_parents.is_empty());
    for id in floor_parents {
        assert_eq!(source_body.parent(&id).unwrap(), after.parent(&id).unwrap());
    }
}

fn floor_support_ids(body: &NurbsBody, folded: &str) -> BTreeSet<String> {
    let mut lower_links = body
        .interfaces
        .iter()
        .filter(|link| {
            (&link.first.parent_id == folded && link.first.axis == 2 && !link.first.upper)
                || (&link.second.parent_id == folded && link.second.axis == 2 && !link.second.upper)
        })
        .collect::<Vec<_>>();
    lower_links.sort_by_key(|link| {
        if link.first.parent_id == *folded {
            link.first.domain[0][0]
        } else {
            link.second.domain[0][0]
        }
    });
    let lower_domains = lower_links
        .iter()
        .map(|link| {
            if link.first.parent_id == *folded {
                link.first.domain[0]
            } else {
                link.second.domain[0]
            }
        })
        .collect::<Vec<_>>();
    assert_eq!(lower_domains.len(), 2);
    assert_eq!(
        lower_domains[0],
        [Ratio::new(0, 1).unwrap(), Ratio::new(1, 1).unwrap()]
    );
    assert_eq!(
        lower_domains[1],
        [Ratio::new(1, 1).unwrap(), Ratio::new(2, 1).unwrap()]
    );
    let supports = lower_links
        .iter()
        .map(|link| {
            if link.first.parent_id == *folded {
                link.second.parent_id.clone()
            } else {
                link.first.parent_id.clone()
            }
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(supports.len(), 2);
    supports
}

fn assert_floor_meets_supports(body: &NurbsBody, supports: &BTreeSet<String>) {
    let floor_id = body
        .boundary_regions
        .iter()
        .find(|region| {
            region
                .lineage
                .field("role")
                .ok()
                .and_then(|value| value.text().ok())
                == Some("pocket_floor")
        })
        .expect("the source pocket has one semantic floor region")
        .region
        .parent_id
        .clone();
    let floor_links = body
        .interfaces
        .iter()
        .filter(|link| {
            (link.first.parent_id == floor_id && supports.contains(&link.second.parent_id))
                || (link.second.parent_id == floor_id && supports.contains(&link.first.parent_id))
        })
        .collect::<Vec<_>>();
    assert_eq!(floor_links.len(), 2);
    assert!(floor_links.iter().all(|link| {
        [&link.first, &link.second]
            .iter()
            .any(|region| region.parent_id == floor_id)
            && [&link.first, &link.second]
                .iter()
                .any(|region| supports.contains(&region.parent_id))
    }));
}

fn assert_prepared_pocket_floor_support_map(
    body: &NurbsBody,
    edge: &EmbeddedDesignEdge,
) -> BTreeSet<String> {
    assert_eq!(edge.segments.len(), 1);
    let supports = floor_support_ids(body, &edge.segments[0].parent_id);
    assert_floor_meets_supports(body, &supports);
    supports
}

fn tangent_axes(normal: usize) -> [usize; 2] {
    match normal {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn assert_tangent_basis(body: &NurbsBody, region: &BoundaryRegion) {
    let parent = body.parent(&region.parent_id).unwrap();
    for axis in tangent_axes(region.axis) {
        assert!(
            parent.degrees[axis] >= 2,
            "incident face basis was not enriched"
        );
    }
}

fn assert_floor_support_basis(
    body: &NurbsBody,
    edge: &EmbeddedDesignEdge,
    supports: &BTreeSet<String>,
) {
    assert_eq!(edge.segments.len(), 1);
    let fold = &edge.segments[0];
    let fold_parent = body.parent(&fold.parent_id).unwrap();
    assert_eq!(fold_parent.degrees, [1, 1, 1]);
    assert_eq!(
        fold_parent.knots[fold.crease_axis],
        [
            ratio(0, 1),
            ratio(0, 1),
            ratio(1, 1),
            ratio(2, 1),
            ratio(2, 1)
        ]
    );
    let operation = json::parse(&edge.adjacent_design_faces[0])
        .unwrap()
        .items()
        .unwrap()[0]
        .text()
        .unwrap()
        .to_owned();
    let floor_ids = body
        .boundary_regions
        .iter()
        .filter(|region| {
            region.lineage.field("operation_id").and_then(Json::text) == Ok(operation.as_str())
                && region.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
        })
        .map(|region| region.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    assert!(!floor_ids.is_empty());
    for support in supports {
        let cap_links = body
            .interfaces
            .iter()
            .filter(|link| {
                [&link.first, &link.second].iter().any(|region| {
                    region.parent_id == fold.parent_id && region.axis == fold.axial_axis
                }) && [&link.first, &link.second]
                    .iter()
                    .any(|region| region.parent_id == *support)
            })
            .collect::<Vec<_>>();
        assert_eq!(cap_links.len(), 1, "support has one cap incidence");
        let floor_links = body
            .interfaces
            .iter()
            .filter(|link| {
                [&link.first, &link.second]
                    .iter()
                    .any(|region| region.parent_id == *support)
                    && [&link.first, &link.second]
                        .iter()
                        .any(|region| floor_ids.contains(&region.parent_id))
            })
            .collect::<Vec<_>>();
        assert_eq!(
            floor_links.len(),
            1,
            "support has one floor-lineage interface"
        );
        let cap_link = cap_links[0];
        let fold_region = [&cap_link.first, &cap_link.second]
            .into_iter()
            .find(|region| region.parent_id == fold.parent_id)
            .unwrap();
        let support_region = [&cap_link.first, &cap_link.second]
            .into_iter()
            .find(|region| region.parent_id == *support)
            .unwrap();
        let fold_tangent = tangent_axes(fold_region.axis)
            .iter()
            .position(|axis| *axis == fold.crease_axis)
            .unwrap();
        let support_tangent = if cap_link.orientation.swap {
            1 - fold_tangent
        } else {
            fold_tangent
        };
        let support_axis = tangent_axes(support_region.axis)[support_tangent];
        assert!(
            body.parent(support).unwrap().knots[support_axis].contains(&ratio(1, 2)),
            "support contact knot was not mapped from the fold face"
        );
        for link in cap_links.iter().chain(&floor_links) {
            let support_region = [&link.first, &link.second]
                .into_iter()
                .find(|region| region.parent_id == *support)
                .unwrap();
            assert_tangent_basis(body, support_region);
        }
        let floor_link = floor_links[0];
        let floor_region = [&floor_link.first, &floor_link.second]
            .into_iter()
            .find(|region| floor_ids.contains(&region.parent_id))
            .unwrap();
        assert_tangent_basis(body, floor_region);
        let floor_parent = body.parent(&floor_region.parent_id).unwrap();
        assert!(tangent_axes(floor_region.axis).into_iter().any(|axis| {
            let domain = floor_parent.domain().unwrap()[axis];
            floor_parent.knots[axis]
                .iter()
                .any(|knot| domain[0].cmp_value(knot).is_lt() && knot.cmp_value(&domain[1]).is_lt())
        }));
        assert!(
            floor_parent
                .knots
                .iter()
                .any(|knots| knots.contains(&ratio(7, 8))),
            "the support contact at 1/2 maps through the partial floor face to 7/8"
        );
    }
}

fn multilayer_workflow(name: &str, recipe: &Json) -> Json {
    let source = interchange::build(recipe).unwrap();
    let saved_source = source.to_string();
    let (stock_operation, pocket_operation, depth, floor) = pocket_parameters(recipe);
    let (prepared, preparation) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    assert!(preparation.axial_template_copies > 0);
    let baseline = body(&prepared);
    let (outer, inner) =
        verify_edge_intervals(&baseline, stock_operation, pocket_operation, &depth, &floor);
    // Both sizes are fixed from the prepared geometry before either call.
    let outer_radius = allocated_radius(&baseline, outer);
    let inner_radius = allocated_radius(&baseline, inner);
    let operation = EdgeOperation::Fillet {
        radius_mm: measure(&outer_radius),
    };
    let (edited, report) =
        apply(&prepared, outer, operation).unwrap_or_else(|e| panic!("{name}: {e}"));
    let after = body(&edited);
    let affected = assert_stable(&baseline, &after, outer);
    let expected = signed_change(operation, &depth, false);
    assert_report(&report, &expected, &affected);
    let (source_volume, _) = volume_oracle::integrate(&source, 24);
    let (actual, expected_volume) = assert_volume(source_volume, &after, &expected);
    let replayed = audit_operand(&json::parse(&edited.to_string()).unwrap()).unwrap();
    assert_eq!(replayed, after);
    let mismatches = assert_uncoupled_floor_refusal(&edited, &after, inner, &floor, &inner_radius);
    assert_floor_parents_unchanged(&source, &after);
    assert_eq!(source.to_string(), saved_source);
    object([
        (
            "status",
            text("exterior accepted; uncoupled pocket termination refused"),
        ),
        ("persistent_parents", number(after.parents.len())),
        ("stock_height", rational(&depth)),
        ("pocket_floor", rational(&floor)),
        ("exterior_radius", rational(&outer_radius)),
        ("pocket_radius", rational(&inner_radius)),
        ("actual_volume", number(actual)),
        ("expected_volume", number(expected_volume)),
        ("changed_internal_floor_traces", number(mismatches)),
        ("refusal", text("InteractionWithFeature")),
    ])
}

#[test]
fn one_rectangle_pocket_floor_refusal_is_atomic() {
    let recipe = corpus::named()
        .into_iter()
        .find(|(name, _)| name == "v2_rectangle_blind_pocket")
        .expect("the named rectangular blind-pocket witness is available")
        .1;
    let source = interchange::build(&recipe).unwrap();
    let (_, pocket_operation, depth, floor) = pocket_parameters(&recipe);
    let (prepared, preparation) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    let edge = baseline
        .embedded_edges
        .iter()
        .find(|edge| edge_of_operation(edge, pocket_operation))
        .expect("the prepared pocket has a semantic edge");
    let parent_ids = baseline
        .parents
        .iter()
        .map(|parent| parent.id.clone())
        .collect::<BTreeSet<_>>();
    let floor_supports = assert_prepared_pocket_floor_support_map(&baseline, edge);
    assert_eq!(baseline.parents.len(), preparation.prepared_parents);
    assert_floor_support_basis(&baseline, edge, &floor_supports);
    assert_eq!(
        audit_operand(&prepared).unwrap(),
        baseline,
        "operand replay must reconstruct the same geometry-neutral prepared basis"
    );
    assert_eq!(height(&baseline, edge), depth - floor.clone());
    let radius = allocated_radius(&baseline, edge);
    assert!(radius > Q::zero());
    let changed = assert_uncoupled_floor_refusal(&prepared, &baseline, edge, &floor, &radius);
    assert!(changed > 0);
    assert_eq!(
        baseline
            .parents
            .iter()
            .map(|parent| parent.id.clone())
            .collect::<BTreeSet<_>>(),
        parent_ids
    );
    assert_eq!(floor_supports.len(), 2);
}

#[test]
fn twelve_multilayer_pockets_accept_exterior_edges_and_refuse_uncoupled_floor_terminations() {
    let cases = corpus::named()
        .into_iter()
        .filter(|(name, _)| {
            name.starts_with("v2_rectangle_blind_pocket")
                || name.starts_with("v2_two_through_holes_and_pocket")
        })
        .collect::<Vec<_>>();
    assert_eq!(cases.len(), 12);
    let mut records = BTreeMap::new();
    for (name, recipe) in cases {
        eprintln!("native multilayer public edit: {name}");
        records.insert(name.clone(), multilayer_workflow(&name, &recipe));
        save(
            Path::new("build/embedded-edge-operations"),
            "multilayer-12.json",
            Json::Object(records.clone()),
        );
    }
}
