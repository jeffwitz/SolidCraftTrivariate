//! Public multilayer edits and exact refusals at an uncoupled pocket floor.
#[path = "../support/pocket_cap_boundary.rs"]
mod pocket_cap_boundary;
#[path = "../support/pocket_complex_links.rs"]
mod pocket_complex_links;
use super::*;
use solidcraft_trivariate::{
    geometric_orientation_certificate::{certify_geometric_orientation, InteriorOrientation},
    nurbs_body::codec::parent_json,
    nurbs_fold_edit::edit_canonical_fold,
    nurbs_interface::{BoundaryRegion, InterfaceError, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

fn edge_of_operation(edge: &EmbeddedDesignEdge, operation: &str) -> bool {
    edge.adjacent_design_faces.iter().all(|face| {
        json::parse(face).unwrap().items().unwrap()[0]
            .text()
            .unwrap()
            == operation
    })
}

fn is_floor_cap_region(region: &BoundaryRegion, parent: &NurbsVolume, z: &Q) -> bool {
    if region.axis != 2 {
        return false;
    }
    let fixed = if region.upper { parent.shape[2] - 1 } else { 0 };
    for i in 0..parent.shape[0] {
        for j in 0..parent.shape[1] {
            let control = parent.controls[(i * parent.shape[1] + j) * parent.shape[2] + fixed];
            if Q::new(control[2].into(), control[3].into()) != *z {
                return false;
            }
        }
    }
    true
}

fn assert_lower_boundary_fixed(
    source: &NurbsBody,
    target: &NurbsBody,
    lower_ids: &BTreeSet<String>,
    floor_z: &Q,
) -> usize {
    let source_regions = source
        .boundary_regions
        .iter()
        .filter(|face| lower_ids.contains(&face.region.parent_id))
        .collect::<Vec<_>>();
    let target_regions = target
        .boundary_regions
        .iter()
        .filter(|face| lower_ids.contains(&face.region.parent_id))
        .collect::<Vec<_>>();
    assert_eq!(source_regions, target_regions);
    assert_eq!(source.interfaces, target.interfaces);
    let identity = solidcraft_trivariate::incidence::Orientation {
        swap: false,
        flip_first: false,
        flip_second: false,
    };
    let mut compared = 0;
    for face in &source.boundary_regions {
        if !lower_ids.contains(&face.region.parent_id)
            || is_floor_cap_region(
                &face.region,
                source.parent(&face.region.parent_id).unwrap(),
                floor_z,
            )
        {
            continue;
        }
        let same_region = VolumeInterface {
            first: face.region.clone(),
            second: face.region.clone(),
            orientation: identity,
        };
        same_region
            .compare(
                source.parent(&face.region.parent_id).unwrap(),
                target.parent(&face.region.parent_id).unwrap(),
            )
            .unwrap_or_else(|error| {
                panic!(
                    "lower external boundary changed: {} axis {} upper {} domain {:?}: {error:?}",
                    face.region.parent_id, face.region.axis, face.region.upper, face.region.domain
                )
            });
        compared += 1;
    }
    for link in &source.interfaces {
        let first_lower = lower_ids.contains(&link.first.parent_id);
        let second_lower = lower_ids.contains(&link.second.parent_id);
        if first_lower == second_lower {
            continue;
        }
        let first_source = source.parent(&link.first.parent_id).unwrap();
        let second_source = source.parent(&link.second.parent_id).unwrap();
        if is_floor_cap_region(&link.first, first_source, floor_z)
            && is_floor_cap_region(&link.second, second_source, floor_z)
        {
            // These are internal edges of the complete horizontal cap. Their
            // union is compared by the oriented cap-chain oracle below.
            continue;
        }
        let first = if first_lower {
            target.parent(&link.first.parent_id).unwrap()
        } else {
            first_source
        };
        let second = if second_lower {
            target.parent(&link.second.parent_id).unwrap()
        } else {
            second_source
        };
        link.compare(first, second).unwrap_or_else(|error| {
            panic!(
                "lower-to-neighbor interface changed: {} {:?} <> {} {:?}: {error:?}",
                link.first.parent_id, link.first.domain, link.second.parent_id, link.second.domain
            )
        });
        compared += 1;
    }
    compared
}

fn assert_lower_parent_connectivity(body: &NurbsBody, lower_ids: &BTreeSet<String>) {
    let mut adjacency = lower_ids
        .iter()
        .map(|id| (id.clone(), BTreeSet::new()))
        .collect::<BTreeMap<_, _>>();
    for link in &body.interfaces {
        if lower_ids.contains(&link.first.parent_id) && lower_ids.contains(&link.second.parent_id) {
            adjacency
                .get_mut(&link.first.parent_id)
                .unwrap()
                .insert(link.second.parent_id.clone());
            adjacency
                .get_mut(&link.second.parent_id)
                .unwrap()
                .insert(link.first.parent_id.clone());
        }
    }
    let mut reached = BTreeSet::new();
    let mut pending = lower_ids
        .iter()
        .next()
        .cloned()
        .into_iter()
        .collect::<Vec<_>>();
    while let Some(id) = pending.pop() {
        if !reached.insert(id.clone()) {
            continue;
        }
        pending.extend(adjacency[&id].iter().cloned());
    }
    assert_eq!(
        reached, *lower_ids,
        "lower parent incidence is disconnected"
    );
}

fn assert_lower_orientation_positive(body: &NurbsBody, lower_ids: &BTreeSet<String>) {
    for parent in &body.parents {
        if lower_ids.contains(&parent.id) {
            for cell in parent.extract_bezier().unwrap() {
                let certificate =
                    certify_geometric_orientation(cell.block.degrees, &cell.block.controls);
                assert_eq!(
                    certificate.orientation,
                    InteriorOrientation::Positive,
                    "source lower map {} {:?}: {certificate:?}",
                    parent.id,
                    cell.domain
                );
            }
        }
    }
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

struct FloorTransactionOutcome {
    status: &'static str,
    refusal_code: Option<String>,
}

fn check_floor_transaction_outcome(
    model: &Json,
    current: &NurbsBody,
    edge: &EmbeddedDesignEdge,
    floor: &Q,
    radius: &Q,
) -> (usize, FloorTransactionOutcome) {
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
    let status = match edge_ops::treat_edges(request(model, edge, operation)) {
        EdgeTreatmentOutcome::Accepted {
            model: accepted,
            report,
        } => {
            let result = body(&accepted);
            let before_ids = current
                .parents
                .iter()
                .map(|parent| parent.id.clone())
                .collect::<BTreeSet<_>>();
            let after_ids = result
                .parents
                .iter()
                .map(|parent| parent.id.clone())
                .collect::<BTreeSet<_>>();
            assert_eq!(
                before_ids, after_ids,
                "a floor edit changed persistent parent identities"
            );
            assert_eq!(current.parents.len(), result.parents.len());
            result.validate_structure().unwrap();
            result.validate_interface_orientation().unwrap();
            assert_eq!(audit_operand(&accepted).unwrap(), result);
            let before_cap = pocket_cap_boundary::boundary(current, floor)
                .unwrap_or_else(|reason| panic!("current floor cap: {reason}"));
            let after_cap = pocket_cap_boundary::boundary(&result, floor)
                .unwrap_or_else(|reason| panic!("treated floor cap: {reason}"));
            pocket_cap_boundary::same_boundary(&before_cap, &after_cap)
                .unwrap_or_else(|reason| panic!("floor material boundary changed: {reason}"));
            assert!(!report.chains.is_empty());
            FloorTransactionOutcome {
                status: "accepted",
                refusal_code: None,
            }
        }
        EdgeTreatmentOutcome::Refused {
            code,
            details,
            previous_model,
        } => {
            assert!(
                !details.explanation.is_empty(),
                "typed refusal needs details"
            );
            assert_eq!(previous_model.to_string(), saved);
            FloorTransactionOutcome {
                status: "refused",
                refusal_code: Some(format!("{code:?}")),
            }
        }
    };
    assert_eq!(model.to_string(), saved);
    (changed_floor_traces, status)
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

fn assert_floor_parents_unchanged(prepared: &NurbsBody, after: &NurbsBody) {
    let floor_parents = prepared
        .boundary_regions
        .iter()
        .filter(|face| {
            face.lineage.field("role").ok().and_then(|v| v.text().ok()) == Some("pocket_floor")
        })
        .map(|face| face.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    assert!(!floor_parents.is_empty());
    for id in floor_parents {
        assert_eq!(
            parent_json(prepared.parent(&id).unwrap()).to_string(),
            parent_json(after.parent(&id).unwrap()).to_string(),
            "exterior treatment changed the prepared floor parent {id}"
        );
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
    let (mismatches, floor_outcome) =
        check_floor_transaction_outcome(&edited, &after, inner, &floor, &inner_radius);
    assert_floor_parents_unchanged(&baseline, &after);
    assert_eq!(source.to_string(), saved_source);
    object([
        (
            "status",
            text("exterior accepted; pocket-floor transaction checked atomically"),
        ),
        ("floor_classification", text("exploration_only")),
        ("floor_treatment", text(floor_outcome.status)),
        (
            "floor_refusal_code",
            floor_outcome
                .refusal_code
                .map_or(Json::Null, |code| text(code)),
        ),
        ("persistent_parents", number(after.parents.len())),
        ("stock_height", rational(&depth)),
        ("pocket_floor", rational(&floor)),
        ("exterior_radius", rational(&outer_radius)),
        ("pocket_radius", rational(&inner_radius)),
        ("actual_volume", number(actual)),
        ("expected_volume", number(expected_volume)),
        ("changed_internal_floor_traces", number(mismatches)),
    ])
}

#[test]
fn twelve_multilayer_pockets_record_floor_outcomes_as_exploration() {
    let cases = corpus::named()
        .into_iter()
        .filter(|(name, _)| {
            name.starts_with("v2_rectangle_blind_pocket")
                || name.starts_with("v2_two_through_holes_and_pocket")
        })
        .collect::<Vec<_>>();
    assert_eq!(cases.len(), 12);
    let mut records = BTreeMap::new();
    let mut exploration_accepted = 0;
    let mut refusals_by_code = BTreeMap::<String, usize>::new();
    let mut unexpected_outcomes = Vec::new();
    for (name, recipe) in cases {
        let result = multilayer_workflow(&name, &recipe);
        assert_eq!(
            result
                .field("floor_classification")
                .and_then(Json::text)
                .unwrap(),
            "exploration_only"
        );
        match result
            .field("floor_treatment")
            .and_then(Json::text)
            .unwrap()
        {
            "accepted" => exploration_accepted += 1,
            "refused" => {
                let code = result
                    .field("floor_refusal_code")
                    .and_then(Json::text)
                    .expect("a refusal records its typed code");
                *refusals_by_code.entry(code.to_owned()).or_default() += 1;
            }
            other => {
                unexpected_outcomes.push((name.clone(), other.to_owned()));
            }
        }
        records.insert(name.clone(), result);
        save(
            Path::new("build/embedded-edge-operations"),
            "multilayer-12.json",
            Json::Object(records.clone()),
        );
    }
    assert_eq!(
        exploration_accepted + refusals_by_code.values().sum::<usize>(),
        12
    );
    assert!(
        unexpected_outcomes.is_empty(),
        "unclassified floor outcomes: {unexpected_outcomes:?}"
    );
    let refusals = refusals_by_code
        .iter()
        .map(|(code, count)| (code.clone(), number(count)))
        .collect();
    save(
        Path::new("build/embedded-edge-operations"),
        "multilayer-12-summary.json",
        object([
            ("classification", text("exploration_only")),
            ("support_required_successes", number(0)),
            ("exploration_accepted", number(exploration_accepted)),
            ("refusals_by_code", Json::Object(refusals)),
            ("unexpected_errors", number(unexpected_outcomes.len())),
            ("cases", number(12)),
        ]),
    );
}

fn floor_parent_ids(body: &NurbsBody, operation: &str) -> BTreeSet<String> {
    let ids = body
        .boundary_regions
        .iter()
        .filter(|region| {
            region.lineage.field("operation_id").and_then(Json::text) == Ok(operation)
                && region.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
        })
        .map(|region| region.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    assert_eq!(ids.len(), 1);
    ids
}

fn assert_pocket_transaction(
    baseline: &NurbsBody,
    candidate: &NurbsBody,
    treated: &Json,
    fold_id: &str,
    lower_ids: &BTreeSet<String>,
    floor: &Q,
) {
    assert_eq!(
        baseline
            .parents
            .iter()
            .map(|parent| &parent.id)
            .collect::<Vec<_>>(),
        candidate
            .parents
            .iter()
            .map(|parent| &parent.id)
            .collect::<Vec<_>>(),
    );
    for original in &baseline.parents {
        if original.id != fold_id && !lower_ids.contains(&original.id) {
            assert_eq!(candidate.parent(&original.id).unwrap(), original);
        }
    }
    assert_eq!(candidate.interfaces, baseline.interfaces);
    candidate.validate_structure().unwrap();
    candidate.validate_interface_orientation().unwrap();
    assert_lower_parent_connectivity(candidate, lower_ids);
    assert_lower_orientation_positive(candidate, lower_ids);
    pocket_complex_links::assert_polygonal_three_ball(baseline, lower_ids);
    pocket_complex_links::assert_polygonal_three_ball(candidate, lower_ids);
    assert_lower_boundary_fixed(baseline, candidate, lower_ids, floor);
    let source_cap = pocket_cap_boundary::boundary(baseline, floor).unwrap();
    let candidate_cap = pocket_cap_boundary::boundary(candidate, floor).unwrap();
    pocket_cap_boundary::same_boundary(&source_cap, &candidate_cap).unwrap();
    assert_eq!(
        audit_operand(&json::parse(&treated.to_string()).unwrap()).unwrap(),
        *candidate
    );
}

fn parameter_value(value: Ratio) -> Q {
    Q::new(value.numerator().into(), value.denominator().into())
}

fn assert_new_trace_knots(
    baseline: &NurbsBody,
    candidate: &NurbsBody,
    interface: &VolumeInterface,
    source: &BoundaryRegion,
    target: &BoundaryRegion,
) -> usize {
    let source_before = baseline.parent(&source.parent_id).unwrap();
    let source_after = candidate.parent(&source.parent_id).unwrap();
    let target_before = baseline.parent(&target.parent_id).unwrap();
    let target_after = candidate.parent(&target.parent_id).unwrap();
    let mut missing = 0;
    for first in 0..2 {
        let second = if interface.orientation.swap {
            1 - first
        } else {
            first
        };
        let (from, to) = if source == &interface.first {
            (first, second)
        } else {
            (second, first)
        };
        let source_axis = tangent_axes(source.axis)[from];
        let target_axis = tangent_axes(target.axis)[to];
        let [a, b] = source.domain[from].map(parameter_value);
        let [c, d] = target.domain[to].map(parameter_value);
        let reverse = [
            interface.orientation.flip_first,
            interface.orientation.flip_second,
        ][first];
        let unique = source_after.knots[source_axis]
            .iter()
            .copied()
            .map(parameter_value)
            .collect::<BTreeSet<_>>();
        let before = source_before.knots[source_axis]
            .iter()
            .copied()
            .map(parameter_value)
            .collect::<BTreeSet<_>>();
        for knot in unique
            .difference(&before)
            .filter(|knot| a < **knot && **knot < b)
        {
            let t = (knot - &a) / (&b - &a);
            let mapped = &c + (&d - &c) * if reverse { q(1, 1) - t } else { t };
            let count = |parent: &NurbsVolume| {
                parent.knots[target_axis]
                    .iter()
                    .copied()
                    .filter(|&value| parameter_value(value) == mapped)
                    .count()
            };
            assert_eq!(count(target_after), target_after.degrees[target_axis]);
            missing += usize::from(count(target_before) == 0);
        }
    }
    missing
}

fn assert_exact_contact_knots(
    baseline: &NurbsBody,
    candidate: &NurbsBody,
    edge: &EmbeddedDesignEdge,
    lower_ids: &BTreeSet<String>,
) {
    let fold = &edge.segments[0].parent_id;
    let supports = floor_support_ids(baseline, fold);
    let mut missing = [0; 2];
    for interface in &candidate.interfaces {
        for (source, target) in [
            (&interface.first, &interface.second),
            (&interface.second, &interface.first),
        ] {
            let hop = if &source.parent_id == fold && supports.contains(&target.parent_id) {
                0
            } else if supports.contains(&source.parent_id)
                && lower_ids.contains(&target.parent_id)
                && !supports.contains(&target.parent_id)
            {
                1
            } else {
                continue;
            };
            missing[hop] += assert_new_trace_knots(baseline, candidate, interface, source, target);
            interface
                .compare(
                    candidate.parent(&interface.first.parent_id).unwrap(),
                    candidate.parent(&interface.second.parent_id).unwrap(),
                )
                .unwrap();
        }
    }
    assert!(
        missing.into_iter().all(|count| count > 0),
        "each transfer must add a previously absent exact contact knot: {missing:?}"
    );
}

#[test]
fn pocket_floor_chamfer_closes_adaptive_contact_spans() {
    let recipe = corpus::named()
        .into_iter()
        .find(|(name, _)| name == "v2_rectangle_blind_pocket")
        .expect("the named rectangular blind-pocket witness is available")
        .1;
    let source = interchange::build(&recipe).unwrap();
    let (_, pocket_operation, depth, floor) = pocket_parameters(&recipe);
    let (model, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&model);
    let edge = baseline
        .embedded_edges
        .iter()
        .find(|candidate| edge_of_operation(candidate, pocket_operation))
        .unwrap();
    let radius = allocated_radius(&baseline, edge) / q(2, 1);
    let operation = EdgeOperation::Chamfer {
        setback_first_mm: measure(&radius),
        setback_second_mm: measure(&radius),
    };
    let (treated, report) = apply(&model, edge, operation)
        .unwrap_or_else(|reason| panic!("adaptive pocket chamfer refused: {reason}"));
    let too_large = EdgeOperation::Chamfer {
        setback_first_mm: measure(&q(1000, 1)),
        setback_second_mm: measure(&q(1000, 1)),
    };
    let refusal = apply(&treated, edge, too_large).unwrap_err();
    assert!(refusal.starts_with("SizeExceedsLocalLimit:"), "{refusal}");
    let candidate = body(&treated);
    let mut lower_ids = assert_prepared_pocket_floor_support_map(&baseline, edge);
    lower_ids.extend(floor_parent_ids(&baseline, pocket_operation));
    assert_pocket_transaction(
        &baseline,
        &candidate,
        &treated,
        &edge.segments[0].parent_id,
        &lower_ids,
        &floor,
    );
    assert_exact_contact_knots(&baseline, &candidate, edge, &lower_ids);

    let fold = &edge.segments[0];
    let section_height = depth - floor;
    let actual = pocket_cap_boundary::stored_chamfer_volume(
        &baseline,
        &candidate,
        &fold.parent_id,
        fold.axial_axis,
        &section_height,
    )
    .unwrap();
    let expected = &radius * &radius * section_height / q(2, 1);
    assert_eq!(actual, expected);
    let chain = &report.chains[0];
    let center = value(chain.signed_volume_change_mm3);
    let uncertainty = value(chain.signed_volume_error_bound_mm3.unwrap());
    assert!(&center - &uncertainty <= expected && expected <= center + uncertainty);
}

#[test]
fn one_rectangle_pocket_floor_termination_runs_through_public_transaction() {
    let recipe = corpus::named()
        .into_iter()
        .find(|(name, _)| name == "v2_rectangle_blind_pocket")
        .expect("the named rectangular blind-pocket witness is available")
        .1;
    let source = interchange::build(&recipe).unwrap();
    let (_stock_operation, pocket_operation, depth, floor) = pocket_parameters(&recipe);
    let (prepared, preparation) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    let edge = baseline
        .embedded_edges
        .iter()
        .find(|edge| edge_of_operation(edge, pocket_operation))
        .expect("the prepared pocket has a semantic edge");
    let floor_supports = assert_prepared_pocket_floor_support_map(&baseline, edge);
    assert_eq!(baseline.parents.len(), preparation.prepared_parents);
    assert_floor_support_basis(&baseline, edge, &floor_supports);
    assert_eq!(audit_operand(&prepared).unwrap(), baseline);
    assert_eq!(height(&baseline, edge), depth.clone() - floor.clone());
    let radius = allocated_radius(&baseline, edge);
    assert!(radius > Q::zero());
    let operation = EdgeOperation::Fillet {
        radius_mm: measure(&radius),
    };
    let (treated, report) = apply(&prepared, edge, operation)
        .unwrap_or_else(|reason| panic!("public floor-termination request refused: {reason}"));
    let candidate = body(&treated);
    let floor_ids = floor_parent_ids(&candidate, pocket_operation);
    let mut lower_ids = floor_supports.clone();
    lower_ids.extend(floor_ids.iter().cloned());
    assert_pocket_transaction(
        &baseline,
        &candidate,
        &treated,
        &edge.segments[0].parent_id,
        &lower_ids,
        &floor,
    );

    let floor_region = candidate
        .boundary_regions
        .iter()
        .find(|region| {
            region.lineage.field("operation_id").and_then(Json::text) == Ok(pocket_operation)
                && region.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
        })
        .unwrap();
    let floor_parent = candidate.parent(&floor_region.region.parent_id).unwrap();
    assert!(is_floor_cap_region(
        &floor_region.region,
        floor_parent,
        &floor
    ));
    let fold = &edge.segments[0];
    let fold_cap_curves =
        pocket_cap_boundary::horizontal_face_curves(&candidate, &fold.parent_id, false).unwrap();
    let floor_curves = pocket_cap_boundary::horizontal_face_curves(
        &candidate,
        &floor_region.region.parent_id,
        true,
    )
    .unwrap();
    assert!(
        fold_cap_curves.iter().any(|fold_curve| {
            pocket_cap_boundary::is_curved(fold_curve)
                && floor_curves.iter().any(|floor_curve| {
                    pocket_cap_boundary::is_curved(floor_curve)
                        && pocket_cap_boundary::same_curve_up_to_orientation(
                            fold_curve,
                            floor_curve,
                        )
                })
        }),
        "the visible pocket-floor boundary must contain the exact edited fold conic"
    );

    let mut affected = floor_supports;
    affected.extend(floor_ids);
    affected.insert(fold.parent_id.clone());
    let expected = pocket_cap_boundary::stored_fillet_volume_oracle(
        &baseline,
        &candidate,
        &fold.parent_id,
        fold.axial_axis,
        &radius,
        &(depth.clone() - floor.clone()),
    )
    .unwrap_or_else(|reason| panic!("stored-profile volume oracle refused: {reason}"));
    assert_eq!(report.chains.len(), 1);
    let chain = &report.chains[0];
    assert_eq!(
        chain
            .affected_blocks
            .iter()
            .cloned()
            .collect::<BTreeSet<_>>(),
        affected
    );
    assert!(chain.knot_closure_size > 0);
    assert!(
        chain.singular_sets.iter().any(|set| {
            set.block_id == floor_region.region.parent_id
                && set.parameter_equation.contains("span")
                && set.parameter_equation.contains("u=1 & v=0 & w=1")
                && set.parameter_equation.contains("vanishing order 1")
        }),
        "termination singular strata missing from report: {:?}",
        chain.singular_sets
    );
    let center = value(chain.signed_volume_change_mm3);
    let error = value(chain.signed_volume_error_bound_mm3.unwrap());
    assert!(error >= Q::zero());
    assert!(
        &center - &error <= expected.0 && &center + &error >= expected.1,
        "public volume report does not contain the independent conic oracle"
    );
    let replacement_radius = &radius / q(2, 1);
    let replacement = EdgeOperation::Fillet {
        radius_mm: measure(&replacement_radius),
    };
    let (replaced, replacement_report) = apply(&treated, edge, replacement).unwrap();
    let replaced_body = body(&replaced);
    assert_pocket_transaction(
        &baseline,
        &replaced_body,
        &replaced,
        &fold.parent_id,
        &lower_ids,
        &floor,
    );
    let (direct, _) = apply(&prepared, edge, replacement).unwrap();
    let direct = body(&direct);
    assert_eq!(direct.parents, replaced_body.parents);
    assert_eq!(direct.interfaces, replaced_body.interfaces);
    let replacement_volume = pocket_cap_boundary::stored_fillet_volume_oracle(
        &baseline,
        &replaced_body,
        &fold.parent_id,
        fold.axial_axis,
        &replacement_radius,
        &(depth - floor),
    )
    .unwrap();
    let delta = (
        replacement_volume.0 - expected.1,
        replacement_volume.1 - expected.0,
    );
    let replacement_chain = &replacement_report.chains[0];
    let center = value(replacement_chain.signed_volume_change_mm3);
    let bound = value(replacement_chain.signed_volume_error_bound_mm3.unwrap());
    assert!(&center - &bound <= delta.0 && center + bound >= delta.1);
}
