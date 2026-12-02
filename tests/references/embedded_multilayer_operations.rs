//! Public multilayer edits and exact refusals at an uncoupled pocket floor.
#[path = "../support/pocket_cap_boundary.rs"]
mod pocket_cap_boundary;
#[path = "../support/pocket_complex_links.rs"]
mod pocket_complex_links;
#[path = "../support/pocket_trace_candidate.rs"]
mod pocket_trace_candidate;
use super::*;
use solidcraft_trivariate::{
    geometric_orientation_certificate::{
        certify_geometric_orientation, BoundarySide, InteriorOrientation, SingularBoundaryStratum,
    },
    nurbs_fold_edit::edit_canonical_fold,
    nurbs_interface::{BoundaryRegion, InterfaceError, VolumeInterface},
    nurbs_volume::NurbsVolume,
    spatial_certificate::{certify_spatial, CertificateBudget},
};

fn edge_of_operation(edge: &EmbeddedDesignEdge, operation: &str) -> bool {
    edge.adjacent_design_faces.iter().all(|face| {
        json::parse(face).unwrap().items().unwrap()[0]
            .text()
            .unwrap()
            == operation
    })
}

fn planar_side_inventory(
    body: &NurbsBody,
    z: &Q,
    parent_ids: &BTreeSet<String>,
) -> Vec<(String, usize, bool)> {
    let mut result = Vec::new();
    for parent in &body.parents {
        if !parent_ids.contains(&parent.id) {
            continue;
        }
        for axis in 0..3 {
            for upper in [false, true] {
                let fixed = if upper { parent.shape[axis] - 1 } else { 0 };
                let sizes = parent.shape;
                let mut planar = true;
                for i in 0..sizes[0] {
                    for j in 0..sizes[1] {
                        for k in 0..sizes[2] {
                            let at = [i, j, k];
                            if at[axis] != fixed {
                                continue;
                            }
                            let control = parent.controls[(i * sizes[1] + j) * sizes[2] + k];
                            let z_control = Q::new(control[2].into(), control[3].into());
                            if z_control != *z {
                                planar = false;
                            }
                        }
                    }
                }
                if planar {
                    result.push((parent.id.clone(), axis, upper));
                }
            }
        }
    }
    result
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

fn is_floor_cap_cell(cell: &solidcraft_trivariate::nurbs_volume::BezierCellView, z: &Q) -> bool {
    let degree = cell.block.degrees;
    [false, true].into_iter().any(|upper| {
        let fixed = if upper { degree[2] } else { 0 };
        (0..=degree[0]).all(|u| {
            (0..=degree[1]).all(|v| {
                let control =
                    cell.block.controls[(u * (degree[1] + 1) + v) * (degree[2] + 1) + fixed];
                Q::new(control[2].into(), control[3].into()) == *z
            })
        })
    })
}

fn assert_lower_boundary_fixed(
    source: &NurbsBody,
    target: &NurbsBody,
    lower_ids: &BTreeSet<String>,
    floor_z: &Q,
) -> usize {
    assert_eq!(source.boundary_regions, target.boundary_regions);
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

    let fold = &edge.segments[0];
    let fold_edit = edit_canonical_fold(
        baseline.parent(&fold.parent_id).unwrap(),
        EdgeOperation::Fillet {
            radius_mm: measure(&radius),
        },
    )
    .unwrap()
    .parent;
    let mut edited_fold = fold_edit.clone();
    for axis in 0..3 {
        if edited_fold.degrees[axis] < 2 {
            edited_fold = edited_fold.elevate_degree(axis, 2).unwrap();
        }
    }
    let mut candidate = baseline.clone();
    let fold_parent_index = candidate
        .parents
        .iter()
        .position(|parent| parent.id == fold.parent_id)
        .unwrap();
    // The face traces copied into the supports come from this exact parent;
    // keep the same degree-elevated representation in the candidate.
    candidate.parents[fold_parent_index] = edited_fold.clone();
    let cap_links = baseline
        .interfaces
        .iter()
        .filter_map(|link| {
            let (source_is_first, source, target) = if link.first.parent_id == fold.parent_id {
                (true, &link.first, &link.second)
            } else if link.second.parent_id == fold.parent_id {
                (false, &link.second, &link.first)
            } else {
                return None;
            };
            (source.axis == fold.axial_axis && floor_supports.contains(&target.parent_id))
                .then_some((link, source_is_first, target.parent_id.clone()))
        })
        .collect::<Vec<_>>();
    assert_eq!(cap_links.len(), 2);
    for (link, source_is_first, support_id) in cap_links {
        let support = candidate.parent(&support_id).unwrap();
        let transferred = pocket_trace_candidate::copy_face_trace(
            &baseline,
            link,
            source_is_first,
            &edited_fold,
            support,
        )
        .unwrap();
        let index = candidate
            .parents
            .iter()
            .position(|parent| parent.id == support_id)
            .unwrap();
        candidate.parents[index] = transferred;
    }
    let ids_after_transfer = candidate
        .parents
        .iter()
        .map(|parent| parent.id.clone())
        .collect::<BTreeSet<_>>();
    assert_eq!(ids_after_transfer, parent_ids);
    candidate
        .parents
        .iter()
        .find(|parent| parent.id == fold.parent_id)
        .map(|_| ())
        .expect("the fold parent remains in the persistent set");
    let operation = json::parse(&edge.adjacent_design_faces[0])
        .unwrap()
        .items()
        .unwrap()[0]
        .text()
        .unwrap()
        .to_owned();
    let floor_ids = candidate
        .boundary_regions
        .iter()
        .filter(|region| {
            region.lineage.field("operation_id").and_then(Json::text) == Ok(operation.as_str())
                && region.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
        })
        .map(|region| region.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    assert!(!floor_ids.is_empty());
    let floor_links = baseline
        .interfaces
        .iter()
        .filter_map(|link| {
            let support_is_first = floor_supports.contains(&link.first.parent_id);
            let support = if support_is_first {
                &link.first
            } else {
                &link.second
            };
            let floor = if support_is_first {
                &link.second
            } else {
                &link.first
            };
            (floor_supports.contains(&support.parent_id) && floor_ids.contains(&floor.parent_id))
                .then_some((
                    link,
                    support_is_first,
                    support.parent_id.clone(),
                    floor.parent_id.clone(),
                ))
        })
        .collect::<Vec<_>>();
    assert_eq!(floor_links.len(), 2);
    for (link, support_is_first, support_id, floor_id) in floor_links {
        let support = candidate.parent(&support_id).unwrap();
        let floor_parent = candidate.parent(&floor_id).unwrap();
        let transferred = pocket_trace_candidate::copy_face_trace(
            &baseline,
            link,
            support_is_first,
            support,
            floor_parent,
        )
        .unwrap();
        let index = candidate
            .parents
            .iter()
            .position(|parent| parent.id == floor_id)
            .unwrap();
        candidate.parents[index] = transferred;
    }
    let floor_regions = candidate
        .boundary_regions
        .iter()
        .filter(|region| {
            region.lineage.field("operation_id").and_then(Json::text) == Ok(operation.as_str())
                && region.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
        })
        .collect::<Vec<_>>();
    assert_eq!(floor_regions.len(), 1);
    let floor_region = &floor_regions[0].region;
    let floor_parent = candidate.parent(&floor_region.parent_id).unwrap();
    assert!(is_floor_cap_region(floor_region, floor_parent, &floor));
    let fold_cap_curves =
        pocket_cap_boundary::horizontal_face_curves(&candidate, &fold.parent_id, false).unwrap();
    let floor_curves =
        pocket_cap_boundary::horizontal_face_curves(&candidate, &floor_region.parent_id, true)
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
    let floor_parent_ids = floor_ids.clone();
    let mut lower_parent_ids = floor_supports.clone();
    lower_parent_ids.extend(floor_parent_ids.iter().cloned());
    let mut modified_ids = floor_supports.clone();
    modified_ids.insert(fold.parent_id.clone());
    modified_ids.extend(floor_parent_ids);
    candidate.validate_structure().unwrap();
    assert_lower_parent_connectivity(&baseline, &lower_parent_ids);
    assert_lower_orientation_positive(&baseline, &lower_parent_ids);
    pocket_complex_links::assert_polygonal_three_ball(&baseline, &lower_parent_ids);
    // This is an inventory only; geometric equality is checked by the
    // oriented cap-boundary overlay below.
    let source_cap_sides = planar_side_inventory(&baseline, &floor, &lower_parent_ids);
    let candidate_cap_sides = planar_side_inventory(&candidate, &floor, &lower_parent_ids);
    assert_eq!(candidate_cap_sides, source_cap_sides);
    let source_cap_boundary = pocket_cap_boundary::boundary(&baseline, &floor)
        .unwrap_or_else(|reason| panic!("source cap boundary: {reason}"));
    let candidate_cap_boundary = pocket_cap_boundary::boundary(&candidate, &floor)
        .unwrap_or_else(|reason| panic!("candidate cap boundary: {reason}"));
    pocket_cap_boundary::same_boundary(&source_cap_boundary, &candidate_cap_boundary)
        .unwrap_or_else(|reason| panic!("lower material cap changed: {reason}"));
    baseline.validate_interface_orientation().unwrap();
    candidate.validate_interface_orientation().unwrap();
    pocket_complex_links::assert_polygonal_three_ball(&candidate, &lower_parent_ids);
    let unchanged_lower_faces =
        assert_lower_boundary_fixed(&baseline, &candidate, &lower_parent_ids, &floor);
    assert!(unchanged_lower_faces > 0);
    for parent_id in &modified_ids {
        let parent = candidate.parent(parent_id).unwrap();
        for cell in parent.extract_bezier().unwrap() {
            let strict = certify_spatial(
                cell.block.degrees,
                &cell.block.controls,
                CertificateBudget::default(),
            );
            let geometric = certify_geometric_orientation(cell.block.degrees, &cell.block.controls);
            assert_eq!(
                geometric.orientation,
                InteriorOrientation::Positive,
                "{} span {:?}: strict {:?} {:?}; geometric {:?}",
                parent.id,
                cell.domain,
                strict.status,
                strict.reason,
                geometric
            );
            let cell_is_floor_cap = is_floor_cap_cell(&cell, &floor);
            if cell_is_floor_cap {
                assert!(
                    geometric.singular_boundary.iter().all(|stratum| {
                        !matches!(
                            stratum.sides.as_slice(),
                            [BoundarySide {
                                axis: 2,
                                upper: true
                            }] | [BoundarySide {
                                axis: 2,
                                upper: false
                            }]
                        )
                    }),
                    "the complete floor-cap face cannot be singular: {} span {:?}: {:?}",
                    parent.id,
                    cell.domain,
                    geometric.singular_boundary
                );
            }
            if parent_id == "pocket_pocket_footprint_below"
                && cell.domain[0] == [ratio(7, 8), ratio(1, 1)]
                && cell.domain[1] == [ratio(0, 1), ratio(1, 8)]
                && cell.domain[2] == [ratio(0, 1), ratio(1, 1)]
            {
                assert!(geometric
                    .singular_boundary
                    .contains(&SingularBoundaryStratum {
                        sides: vec![
                            BoundarySide {
                                axis: 0,
                                upper: true,
                            },
                            BoundarySide {
                                axis: 1,
                                upper: false,
                            },
                            BoundarySide {
                                axis: 2,
                                upper: true,
                            },
                        ],
                        order: 1,
                    }));
            }
        }
    }
    // Degree argument for this polygonal, hole-free rectangular-pocket
    // witness: the extracted lower cell complex is connected and ball-like
    // (edge links are intervals/cycles, vertex links disks/spheres, one
    // connected orientable boundary shell with chi=2, and volume-complex
    // Euler characteristic 1). Exact, oppositely cooriented interfaces cancel
    // internally. Both source and candidate have positive interior Jacobian;
    // non-cap external faces match exactly and the cap has the same simple
    // positive oriented boundary cycle. The source has degree one, so the
    // candidate has degree one; positivity makes its preimage multiplicity
    // one, excluding gaps and overlaps. This argument is specific to this
    // polygonal witness without holes; no public operation is wired here.
    let mut cap_matches = 0;
    let mut remaining_mismatches = Vec::new();
    for link in &candidate.interfaces {
        let result = link.compare(
            candidate.parent(&link.first.parent_id).unwrap(),
            candidate.parent(&link.second.parent_id).unwrap(),
        );
        let incident_to_candidate = modified_ids.contains(&link.first.parent_id)
            || modified_ids.contains(&link.second.parent_id);
        if incident_to_candidate {
            if result.is_ok()
                && [&link.first, &link.second].iter().any(|region| {
                    region.parent_id == fold.parent_id
                        && region.axis == fold.axial_axis
                        && !region.upper
                })
            {
                cap_matches += 1;
            }
            if let Err(InterfaceError::TraceMismatch { domain }) = result {
                remaining_mismatches.push((
                    link.first.parent_id.clone(),
                    link.second.parent_id.clone(),
                    domain,
                ));
            } else {
                result.unwrap();
            }
        } else {
            result.unwrap();
        }
    }
    assert_eq!(cap_matches, 2, "both folded cap traces transfer exactly");
    assert_eq!(
        remaining_mismatches.len(),
        0,
        "incident links after transfer: {remaining_mismatches:?}"
    );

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
