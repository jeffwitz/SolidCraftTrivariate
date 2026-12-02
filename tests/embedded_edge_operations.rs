//! Public native-parent workflows. The profile-area and stored-map integration
//! oracles do not call the production report or editing constructors.
use num_rational::BigRational as Q;
use num_traits::{One, Signed, ToPrimitive, Zero};
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::{
        self, ConstructionReport, EdgeOperation, EdgeTreatmentOutcome, EdgeTreatmentRequest,
        EdgeTreatmentSelection, RationalMeasure, RefusalCode, RegularityMode, SelectionTarget,
    },
    embedded_edge_edit::{audit_operand, export_operand_step, prepare_operand},
    embedded_edge_prepare::PreparationPolicy,
    interchange,
    json::{self, object, Json},
    nurbs_body::{EmbeddedDesignEdge, NurbsBody},
};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

#[path = "references/embedded_edge_corpus.rs"]
mod corpus;
#[path = "references/multiblock_volume.rs"]
mod volume_oracle;

type Point = [Q; 3];
type Bounds = (Q, Q);

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}
fn ratio(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}
fn value(r: RationalMeasure) -> Q {
    Q::new(r.numerator.into(), r.denominator.into())
}
fn measure(v: &Q) -> RationalMeasure {
    RationalMeasure {
        numerator: v.numer().to_i128().unwrap(),
        denominator: v.denom().to_i128().unwrap(),
    }
}
fn text(v: impl ToString) -> Json {
    Json::String(v.to_string())
}
fn number(v: impl ToString) -> Json {
    Json::Number(v.to_string())
}
fn rational(v: &Q) -> Json {
    Json::Array(vec![number(v.numer()), number(v.denom())])
}
fn difference(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|i| &a[i] - &b[i])
}
fn dot(a: &Point, b: &Point) -> Q {
    (0..3).map(|i| &a[i] * &b[i]).sum()
}
fn cross(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|i| &a[(i + 1) % 3] * &b[(i + 2) % 3] - &a[(i + 2) % 3] * &b[(i + 1) % 3])
}

fn save(directory: &Path, name: &str, data: impl ToString) {
    std::fs::create_dir_all(directory).unwrap();
    std::fs::write(directory.join(name), data.to_string()).unwrap();
}

fn body(model: &Json) -> NurbsBody {
    NurbsBody::from_json(model.field("body").unwrap()).unwrap()
}

fn request(
    model: &Json,
    edge: &EmbeddedDesignEdge,
    operation: EdgeOperation,
) -> EdgeTreatmentRequest {
    EdgeTreatmentRequest {
        operand: model.clone(),
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: edge.adjacent_design_faces.clone(),
                piece_index: edge.piece_index,
            },
            include_tangent_chain: Some(false),
        },
        operation,
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    }
}

fn apply(
    model: &Json,
    edge: &EmbeddedDesignEdge,
    operation: EdgeOperation,
) -> Result<(Json, ConstructionReport), String> {
    match edge_ops::treat_edges(request(model, edge, operation)) {
        EdgeTreatmentOutcome::Accepted { model, report } => Ok((model, report)),
        EdgeTreatmentOutcome::Refused {
            code,
            details,
            previous_model,
        } => {
            assert_eq!(
                previous_model, *model,
                "refusal changed the exact native envelope"
            );
            Err(format!("{code:?}: {}", details.explanation))
        }
    }
}

fn point_segment_distance_squared(point: &Point, a: &Point, b: &Point) -> Q {
    let rail = difference(b, a);
    let length2 = dot(&rail, &rail);
    let t = (dot(&difference(point, a), &rail) / length2)
        .max(Q::zero())
        .min(Q::one());
    let nearest = std::array::from_fn(|i| &a[i] + &t * &rail[i]);
    let delta = difference(point, &nearest);
    dot(&delta, &delta)
}

/// A dimensionless safety factor times an exact geometric bound, rounded down
/// to a dyadic size. This uses every unchanged boundary segment of the fold;
/// it never searches for a size by repeatedly calling the operator under test.
fn allocated_radius(body: &NurbsBody, edge: &EmbeddedDesignEdge) -> Q {
    let mut bound: Option<Q> = None;
    for fold in &edge.segments {
        let parent = body.parent(&fold.parent_id).unwrap();
        let w = parent.domain().unwrap()[2][0];
        let at = |u, v| {
            parent
                .evaluate([ratio(u, 1), ratio(v, 1), w])
                .unwrap()
                .point
        };
        let inner = [at(0, 0), at(1, 0), at(2, 0)];
        let outer = [at(0, 1), at(1, 1), at(2, 1)];
        let corner = &outer[1];
        let maximum = inner
            .iter()
            .chain(&outer)
            .flat_map(|p| difference(p, corner))
            .map(|v| v.abs())
            .max()
            .unwrap();
        let segments = [
            (&inner[0], &inner[1]),
            (&inner[1], &inner[2]),
            (&inner[2], &outer[2]),
            (&outer[0], &inner[0]),
        ];
        let distance2 = segments
            .into_iter()
            .map(|(a, b)| point_segment_distance_squared(corner, a, b))
            .chain([
                dot(
                    &difference(&outer[0], corner),
                    &difference(&outer[0], corner),
                ),
                dot(
                    &difference(&outer[2], corner),
                    &difference(&outer[2], corner),
                ),
            ])
            .min()
            .unwrap();
        assert!(distance2 > Q::zero() && maximum > Q::zero());
        let local = distance2 / (q(16, 1) * maximum);
        bound = Some(bound.map_or(local.clone(), |old| old.min(local)));
    }
    let bound = bound.unwrap();
    let mut size = Q::one();
    while size > bound {
        size /= q(2, 1);
    }
    while &size * q(2, 1) <= bound {
        size *= q(2, 1);
    }
    size
}

fn height(body: &NurbsBody, edge: &EmbeddedDesignEdge) -> Q {
    edge.segments
        .iter()
        .map(|fold| {
            let p = body.parent(&fold.parent_id).unwrap();
            let domain = p.domain().unwrap();
            let at = |w| p.evaluate([domain[0][0], domain[1][0], w]).unwrap().point;
            let d = difference(&at(domain[2][1]), &at(domain[2][0]));
            let square = dot(&d, &d);
            let n = square.numer().to_biguint().unwrap().sqrt();
            let d = square.denom().to_biguint().unwrap().sqrt();
            assert_eq!(&n * &n, square.numer().to_biguint().unwrap());
            assert_eq!(&d * &d, square.denom().to_biguint().unwrap());
            Q::new(n.into(), d.into())
        })
        .sum()
}

fn atan_bounds(x: Q, n: usize) -> Bounds {
    assert!(x > Q::zero() && x < Q::one());
    let mut power = x.clone();
    let mut sum = Q::zero();
    for k in 0..n {
        let term = &power / q((2 * k + 1) as i64, 1);
        if k % 2 == 0 {
            sum += term;
        } else {
            sum -= term;
        }
        power *= &x * &x;
    }
    let remainder = power / q((2 * n + 1) as i64, 1);
    if n % 2 == 0 {
        (sum.clone(), sum + remainder)
    } else {
        (sum.clone() - remainder, sum)
    }
}

// Independent alternating-series enclosure of Machin's identity.
fn pi_bounds() -> Bounds {
    let (a, b) = atan_bounds(q(1, 5), 24);
    let (c, d) = atan_bounds(q(1, 239), 8);
    (q(16, 1) * a - q(4, 1) * d, q(16, 1) * b - q(4, 1) * c)
}

fn edge_frame(body: &NurbsBody, edge: &EmbeddedDesignEdge) -> (Point, Point, Point) {
    let fold = &edge.segments[0];
    let parent = body.parent(&fold.parent_id).unwrap();
    let domain = parent.domain().unwrap();
    let at = |u, w| {
        parent
            .evaluate([ratio(u, 1), Ratio::one(), w])
            .unwrap()
            .point
    };
    let e = at(1, domain[2][0]);
    (
        difference(&at(0, domain[2][0]), &e),
        difference(&at(2, domain[2][0]), &e),
        difference(&at(1, domain[2][1]), &e),
    )
}

fn signed_change(operation: EdgeOperation, edge_height: &Q, added: bool) -> Bounds {
    let (lo, hi) = match operation {
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } => {
            let exact = value(a) * value(b) * edge_height / q(2, 1);
            (exact.clone(), exact)
        }
        EdgeOperation::Fillet { radius_mm } => {
            let r = value(radius_mm);
            let factor = &r * &r * edge_height;
            let (pl, ph) = pi_bounds();
            (
                &factor * (Q::one() - ph / q(4, 1)),
                factor * (Q::one() - pl / q(4, 1)),
            )
        }
    };
    if added {
        (lo, hi)
    } else {
        (-hi, -lo)
    }
}

fn assert_report(report: &ConstructionReport, expected: &Bounds, affected: &BTreeSet<String>) {
    assert_eq!(report.chains.len(), 1);
    let chain = &report.chains[0];
    assert!(chain.singular_sets.is_empty());
    assert_eq!(chain.knot_closure_size, 0);
    assert_eq!(
        chain
            .affected_blocks
            .iter()
            .cloned()
            .collect::<BTreeSet<_>>(),
        *affected
    );
    let center = value(chain.signed_volume_change_mm3);
    let bound = value(chain.signed_volume_error_bound_mm3.unwrap());
    assert!(bound >= Q::zero());
    assert!(
        &center - &bound <= expected.0 && &center + &bound >= expected.1,
        "certified interval does not contain independent rational area enclosure"
    );
}

fn assert_stable(
    before: &NurbsBody,
    after: &NurbsBody,
    edge: &EmbeddedDesignEdge,
) -> BTreeSet<String> {
    let affected = edge
        .segments
        .iter()
        .map(|s| s.parent_id.clone())
        .collect::<BTreeSet<_>>();
    assert_eq!(
        before.parents.iter().map(|p| &p.id).collect::<Vec<_>>(),
        after.parents.iter().map(|p| &p.id).collect::<Vec<_>>()
    );
    assert_eq!(before.interfaces, after.interfaces);
    assert_eq!(before.embedded_edges, after.embedded_edges);
    for parent in &before.parents {
        if !affected.contains(&parent.id) {
            assert_eq!(
                parent,
                after.parent(&parent.id).unwrap(),
                "unselected native parent changed"
            );
        }
    }
    after.validate_structure().unwrap();
    affected
}

fn assert_volume(source_volume: f64, body: &NurbsBody, total: &Bounds) -> (f64, f64) {
    let view = body.conforming_view().unwrap();
    let (volume, minimum) = volume_oracle::integrate(&view, 24);
    let expected = source_volume + ((&total.0 + &total.1) / q(2, 1)).to_f64().unwrap();
    let tolerance = 2e-8 + 2e-11 * source_volume.abs();
    assert!(
        minimum > 0.0,
        "diagnostic sampled Jacobian became nonpositive"
    );
    assert!(
        (volume - expected).abs() <= tolerance,
        "stored volume {volume} != independent {expected}; tolerance {tolerance}"
    );
    (volume, expected)
}

fn sequence(name: &str, source: &Json, steps: usize, export: bool) -> Result<Json, String> {
    let directory = Path::new("build/embedded-edge-operations").join(name);
    let original = source.clone();
    let (prepared, preparation) = prepare_operand(source, &PreparationPolicy::default())
        .map_err(|e| format!("prepare: {e:?}"))?;
    assert_eq!(*source, original);
    let baseline = body(&prepared);
    assert!(baseline.embedded_edges.len() >= steps);
    let edges = baseline.embedded_edges[..steps].to_vec();
    let sizes = edges
        .iter()
        .map(|e| allocated_radius(&baseline, e))
        .collect::<Vec<_>>();
    let heights = edges
        .iter()
        .map(|e| height(&baseline, e))
        .collect::<Vec<_>>();
    let (source_volume, source_minimum) = volume_oracle::integrate(source, 24);
    assert!(source_minimum > 0.0);
    let mut model = prepared;
    let mut current = baseline.clone();
    let mut total = (Q::zero(), Q::zero());
    if export {
        save(&directory, "prepared.json", &model);
        save(
            &directory,
            "prepared.view.json",
            baseline.conforming_view().unwrap(),
        );
        save(
            &directory,
            "prepared.step",
            export_operand_step(&model).map_err(|e| format!("STEP: {e:?}"))?,
        );
    }
    let mut records = Vec::new();
    let mut first_change = None;
    for step in 0..=steps {
        let index = if step == steps { 0 } else { step };
        let r = &sizes[index];
        let operation = if step == 0 {
            EdgeOperation::Chamfer {
                setback_first_mm: measure(r),
                setback_second_mm: measure(&(r / q(2, 1))),
            }
        } else {
            EdgeOperation::Fillet {
                radius_mm: measure(r),
            }
        };
        let changed = signed_change(operation, &heights[index], false);
        let delta = if step == steps {
            let (lo, hi) = first_change.as_ref().unwrap();
            (changed.0.clone() - hi, changed.1.clone() - lo)
        } else {
            changed.clone()
        };
        if step == 0 {
            first_change = Some(changed);
        }
        let (next, report) = match apply(&model, &edges[index], operation) {
            Ok(result) => result,
            Err(reason) => {
                save(&directory, "refused-input.json", &model);
                return Err(format!("step {step}: {reason}"));
            }
        };
        let next_body = body(&next);
        if step == steps {
            for fold in &edges[index].segments {
                let old = current.parent(&fold.parent_id).unwrap();
                let replacement = next_body.parent(&fold.parent_id).unwrap();
                assert_eq!(
                    old.degrees, replacement.degrees,
                    "replacement changed degree"
                );
                assert_eq!(
                    old.knots, replacement.knots,
                    "replacement changed the prepared knot vectors"
                );
                assert_eq!(
                    old.shape, replacement.shape,
                    "replacement changed the control-lattice dimensions"
                );
            }
        }
        let affected = assert_stable(&current, &next_body, &edges[index]);
        assert_report(&report, &delta, &affected);
        total.0 += &delta.0;
        total.1 += &delta.1;
        let (actual, expected) = assert_volume(source_volume, &next_body, &total);
        records.push(object([
            ("step", number(step)),
            ("edge", number(index)),
            ("size", rational(r)),
            ("parents", number(next_body.parents.len())),
            ("actual_volume", number(actual)),
            ("expected_volume", number(expected)),
            ("delta_lower", rational(&delta.0)),
            ("delta_upper", rational(&delta.1)),
        ]));
        model = next;
        current = next_body;
        if export {
            save(&directory, &format!("state-{step}.json"), &model);
            save(
                &directory,
                &format!("state-{step}.view.json"),
                current.conforming_view().unwrap(),
            );
            save(
                &directory,
                &format!("state-{step}.step"),
                export_operand_step(&model).map_err(|e| format!("STEP: {e:?}"))?,
            );
        }
        save(&directory, "sequence.json", Json::Array(records.clone()));
    }
    let roundtrip = json::parse(&model.to_string()).unwrap();
    assert_eq!(
        audit_operand(&roundtrip).map_err(|e| format!("replay: {e:?}"))?,
        current
    );
    let result = object([
        ("status", text("accepted")),
        ("prepared_parents", number(preparation.prepared_parents)),
        ("final_parents", number(current.parents.len())),
        ("operations", Json::Array(records)),
    ]);
    save(&directory, "result.json", &result);
    Ok(result)
}

#[test]
fn fifty_perforated_plates_support_three_edges_and_replacement_without_parent_growth() {
    let mut records = BTreeMap::new();
    let mut failures = Vec::new();
    for (name, _base, recipe) in corpus::multiblock() {
        eprintln!("native public edit: {name}");
        let source = interchange::build(&recipe).unwrap();
        let result = match sequence(&name, &source, 3, false) {
            Ok(result) => result,
            Err(reason) => {
                failures.push(format!("{name}: {reason}"));
                object([("status", text("refused")), ("reason", text(reason))])
            }
        };
        records.insert(name, result);
        save(
            Path::new("build/embedded-edge-operations"),
            "multiblock-50.json",
            Json::Object(records.clone()),
        );
    }
    assert_eq!(records.len(), 50);
    assert!(
        failures.is_empty(),
        "required public workflows refused:\n{}",
        failures.join("\n")
    );
}

#[test]
fn native_t2_treats_all_four_corners_and_replays_the_same_five_parents() {
    let square = corpus::polygon("square", &[[0, 0], [12, 0], [12, 12], [0, 12]]);
    for rotation in 0..6 {
        let source =
            interchange::build(&corpus::placed(square.clone(), rotation, 2, [-7, 11, 5])).unwrap();
        let result = sequence(&format!("t2-pose-{rotation}"), &source, 4, rotation == 0).unwrap();
        assert_eq!(
            result
                .field("prepared_parents")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            5
        );
        assert_eq!(
            result
                .field("final_parents")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            5
        );
    }
}

#[test]
fn named_perforated_plate_exports_the_complete_parent_preserving_workflow() {
    let recipe = corpus::plate(40, 40, 12, [20, 20], 5, "stock-op");
    let source = interchange::build(&recipe).unwrap();
    sequence("named-perforated-plate", &source, 3, true).unwrap();
}

#[test]
fn concave_edge_admits_added_material_only_with_global_clearance() {
    let recipe = corpus::polygon(
        "reentrant",
        &[[0, 0], [30, 0], [30, 10], [10, 10], [10, 30], [0, 30]],
    );
    let source = interchange::build(&recipe).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    let edge = baseline
        .embedded_edges
        .iter()
        .find(|edge| {
            let (a, b, w) = edge_frame(&baseline, edge);
            dot(&cross(&a, &b), &w) < Q::zero()
        })
        .unwrap();
    let r = allocated_radius(&baseline, edge);
    let op = EdgeOperation::Fillet {
        radius_mm: measure(&r),
    };
    let (edited, report) = apply(&prepared, edge, op).unwrap();
    let after = body(&edited);
    let affected = assert_stable(&baseline, &after, edge);
    let expected = signed_change(op, &height(&baseline, edge), true);
    assert_report(&report, &expected, &affected);
    assert!(expected.0 > Q::zero());
    let (v, _) = volume_oracle::integrate(&source, 24);
    assert_volume(v, &after, &expected);
    assert_eq!(audit_operand(&edited).unwrap(), after);
}

#[test]
fn vertical_edge_size_matrix_requires_small_operations_to_be_admitted() {
    let recipe = corpus::polygon(
        "reentrant",
        &[[0, 0], [30, 0], [30, 10], [10, 10], [10, 30], [0, 30]],
    );
    let source = interchange::build(&recipe).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    assert_eq!(baseline.embedded_edges.len(), 6);
    let sizes = [q(1, 4), q(1, 2), q(1, 1)];
    let mut cases = 0;
    for edge in &baseline.embedded_edges {
        let (first, second, axial) = edge_frame(&baseline, edge);
        let adds_material = dot(&cross(&first, &second), &axial) < Q::zero();
        let edge_height = height(&baseline, edge);
        for size in &sizes {
            let operations = [
                EdgeOperation::Fillet {
                    radius_mm: measure(size),
                },
                EdgeOperation::Chamfer {
                    setback_first_mm: measure(size),
                    setback_second_mm: measure(size),
                },
            ];
            for operation in operations {
                let (edited, report) = apply(&prepared, edge, operation).unwrap_or_else(|error| {
                    panic!(
                        "edge {:?}, size {size}, operation {operation:?}: {error}",
                        edge.adjacent_design_faces
                    )
                });
                let after = body(&edited);
                let affected = assert_stable(&baseline, &after, edge);
                assert_report(
                    &report,
                    &signed_change(operation, &edge_height, adds_material),
                    &affected,
                );
                if adds_material
                    && *size == q(1, 4)
                    && matches!(operation, EdgeOperation::Chamfer { .. })
                {
                    assert_eq!(audit_operand(&edited).unwrap(), after);
                }
                cases += 1;
            }
        }
    }
    assert_eq!(cases, 36);

    let reentrant = baseline
        .embedded_edges
        .iter()
        .find(|edge| {
            let (first, second, axial) = edge_frame(&baseline, edge);
            dot(&cross(&first, &second), &axial) < Q::zero()
        })
        .unwrap();
    let too_large = EdgeOperation::Chamfer {
        setback_first_mm: RationalMeasure {
            numerator: 1000,
            denominator: 1,
        },
        setback_second_mm: RationalMeasure {
            numerator: 1000,
            denominator: 1,
        },
    };
    let refusal = apply(&prepared, reentrant, too_large).unwrap_err();
    assert!(refusal.starts_with("SizeExceedsLocalLimit:"), "{refusal}");
}

fn vertical_sweep_shapes() -> Vec<(&'static str, Vec<[i64; 2]>)> {
    vec![
        (
            "L",
            vec![[0, 0], [30, 0], [30, 10], [10, 10], [10, 30], [0, 30]],
        ),
        ("Vnotch", vec![[0, 0], [48, 0], [48, 36], [24, 18], [0, 36]]),
        ("triangle", vec![[0, 0], [12, 0], [0, 16]]),
        (
            "U",
            vec![
                [0, 0],
                [40, 0],
                [40, 30],
                [28, 30],
                [28, 12],
                [12, 12],
                [12, 30],
                [0, 30],
            ],
        ),
    ]
}

fn vertical_sweep_operations(size: &Q) -> [(&'static str, EdgeOperation); 4] {
    let twice = size * q(2, 1);
    [
        (
            "fillet",
            EdgeOperation::Fillet {
                radius_mm: measure(size),
            },
        ),
        (
            "symmetric chamfer",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(size),
                setback_second_mm: measure(size),
            },
        ),
        (
            "chamfer (s,2s)",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(size),
                setback_second_mm: measure(&twice),
            },
        ),
        (
            "chamfer (2s,s)",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(&twice),
                setback_second_mm: measure(size),
            },
        ),
    ]
}

fn assert_replacement_basis(before: &NurbsBody, after: &NurbsBody, edge: &EmbeddedDesignEdge) {
    assert_eq!(
        before.parents.iter().map(|p| &p.id).collect::<Vec<_>>(),
        after.parents.iter().map(|p| &p.id).collect::<Vec<_>>()
    );
    assert_eq!(before.parents.len(), after.parents.len());
    for parent_id in edge.segments.iter().map(|segment| &segment.parent_id) {
        let old = before.parent(parent_id).unwrap();
        let new = after.parent(parent_id).unwrap();
        assert_eq!(old.degrees, new.degrees, "replacement changed degree");
        assert_eq!(old.knots, new.knots, "replacement changed knot vectors");
        assert_eq!(old.shape, new.shape, "replacement changed control lattice");
    }
}

fn run_vertical_edge_operation_sweep(sizes: &[Q], replacements: bool) {
    for (name, points) in vertical_sweep_shapes() {
        let source = interchange::build(&corpus::polygon(name, &points)).unwrap();
        let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
        let baseline = body(&prepared);
        let mut accepted = vec![vec![vec![false; sizes.len()]; 4]; baseline.embedded_edges.len()];

        for (edge_index, edge) in baseline.embedded_edges.iter().enumerate() {
            let (first, second, axial) = edge_frame(&baseline, edge);
            let concave = dot(&cross(&first, &second), &axial) < Q::zero();
            let adds_material = concave;
            let edge_height = height(&baseline, edge);
            for (size_index, size) in sizes.iter().enumerate() {
                for (operation_index, (operation_name, operation)) in
                    vertical_sweep_operations(size).into_iter().enumerate()
                {
                    let context = format!(
                        "{name} edge {edge_index} {} {operation_name} at {size} mm ({operation:?})",
                        if concave { "concave" } else { "convex" }
                    );
                    match apply(&prepared, edge, operation) {
                        Ok((edited, report)) => {
                            accepted[edge_index][operation_index][size_index] = true;
                            let after = body(&edited);
                            let affected = assert_stable(&baseline, &after, edge);
                            assert_report(
                                &report,
                                &signed_change(operation, &edge_height, adds_material),
                                &affected,
                            );
                        }
                        Err(reason) => {
                            let code = reason.split(':').next().unwrap_or("?");
                            assert_eq!(
                                code, "SizeExceedsLocalLimit",
                                "unexpected refusal for {context}: {reason}"
                            );
                            assert!(
                                !reason.contains("CertificateNegative")
                                    && !reason.contains("CertificateIndeterminate"),
                                "certificate failure before size limit for {context}: {reason}"
                            );
                        }
                    }
                }
            }
            for operation_index in 0..4 {
                let mut saw_size_refusal = false;
                for accepted_size in &accepted[edge_index][operation_index] {
                    if *accepted_size {
                        assert!(
                            !saw_size_refusal,
                            "nonmonotone size admission for {name} edge {edge_index}, operation {operation_index}"
                        );
                    } else {
                        saw_size_refusal = true;
                    }
                }
            }

            if replacements {
                let common = accepted[edge_index][0]
                    .iter()
                    .zip(&accepted[edge_index][1])
                    .enumerate()
                    .filter_map(|(index, (fillet, chamfer))| (*fillet && *chamfer).then_some(index))
                    .last()
                    .unwrap_or_else(|| {
                        panic!("no common symmetric replacement size: {name} edge {edge_index}")
                    });
                let size = &sizes[common];
                let operations = vertical_sweep_operations(size);
                let fillet = operations[0].1;
                let chamfer = operations[1].1;
                for (first_op, second_op) in [(chamfer, fillet), (fillet, chamfer)] {
                    let (first_model, _) =
                        apply(&prepared, edge, first_op).unwrap_or_else(|error| {
                            panic!("{name} edge {edge_index}: first replacement step: {error}")
                        });
                    let first_body = body(&first_model);
                    assert_stable(&baseline, &first_body, edge);
                    let (second_model, _) =
                        apply(&first_model, edge, second_op).unwrap_or_else(|error| {
                            panic!("{name} edge {edge_index}: second replacement step: {error}")
                        });
                    let second_body = body(&second_model);
                    assert_stable(&first_body, &second_body, edge);
                    assert_replacement_basis(&first_body, &second_body, edge);
                    assert_eq!(audit_operand(&second_model).unwrap(), second_body);
                }
            }
        }

        assert!(
            accepted
                .iter()
                .all(|edge| edge.iter().any(|kind| kind.iter().any(|ok| *ok))),
            "at least one treatment must be admitted for every edge of {name}"
        );
        let edge = &baseline.embedded_edges[0];
        let too_large = EdgeOperation::Chamfer {
            setback_first_mm: RationalMeasure {
                numerator: 1000,
                denominator: 1,
            },
            setback_second_mm: RationalMeasure {
                numerator: 1000,
                denominator: 1,
            },
        };
        let refusal = apply(&prepared, edge, too_large).unwrap_err();
        assert!(
            refusal.starts_with("SizeExceedsLocalLimit:"),
            "{name} atomic refusal: {refusal}"
        );
    }
}

#[test]
fn vertical_edge_operation_sweep_t2() {
    run_vertical_edge_operation_sweep(&[q(1, 8), q(1, 2), q(1, 1)], false);
}

#[test]
fn vertical_edge_operation_sweep() {
    run_vertical_edge_operation_sweep(
        &[
            q(1, 16),
            q(1, 8),
            q(1, 4),
            q(1, 2),
            q(1, 1),
            q(2, 1),
            q(3, 1),
        ],
        true,
    );
}

#[test]
fn nonorthogonal_rational_corner_has_a_certified_physical_volume_change() {
    let source = interchange::build(&corpus::polygon(
        "metric-triangle",
        &[[0, 0], [12, 0], [0, 16]],
    ))
    .unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    let edge = baseline
        .embedded_edges
        .iter()
        .find(|edge| {
            let (a, b, _) = edge_frame(&baseline, edge);
            !dot(&a, &b).is_zero()
        })
        .unwrap();
    let (a, b, _) = edge_frame(&baseline, edge);
    let norm = |v: &Point| {
        let s = dot(v, v);
        Q::new(
            s.numer().to_biguint().unwrap().sqrt().into(),
            s.denom().to_biguint().unwrap().sqrt().into(),
        )
    };
    let c = dot(&a, &b) / (norm(&a) * norm(&b));
    let s = norm(&cross(&a, &b)) / (norm(&a) * norm(&b));
    let half_angle = &s / (Q::one() + &c);
    let (al, ah) = atan_bounds(half_angle.clone(), 64);
    let (pl, ph) = pi_bounds();
    let r = allocated_radius(&baseline, edge);
    let factor = &r * &r * height(&baseline, edge);
    let area = (
        Q::one() / &half_angle - ph / q(2, 1) + al,
        Q::one() / half_angle - pl / q(2, 1) + ah,
    );
    let expected = (-&factor * &area.1, -&factor * &area.0);
    let op = EdgeOperation::Fillet {
        radius_mm: measure(&r),
    };
    let (edited, report) = apply(&prepared, edge, op).unwrap();
    let after = body(&edited);
    let affected = assert_stable(&baseline, &after, edge);
    assert_report(&report, &expected, &affected);
    let (v, _) = volume_oracle::integrate(&source, 24);
    assert_volume(v, &after, &expected);
}

#[test]
fn asymmetric_chamfer_uses_the_requested_face_order() {
    let source = interchange::build(&corpus::polygon(
        "ordered",
        &[[0, 0], [12, 0], [12, 12], [0, 12]],
    ))
    .unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    let first = &baseline.embedded_edges[0];
    let r = allocated_radius(&baseline, first);
    let op = EdgeOperation::Chamfer {
        setback_first_mm: measure(&r),
        setback_second_mm: measure(&(&r / q(2, 1))),
    };
    let mut reverse = first.clone();
    reverse.adjacent_design_faces.swap(0, 1);
    let reversed = EdgeOperation::Chamfer {
        setback_first_mm: measure(&(&r / q(2, 1))),
        setback_second_mm: measure(&r),
    };
    let (a, _) = apply(&prepared, first, op).unwrap();
    let (b, _) = apply(&prepared, &reverse, reversed).unwrap();
    assert_eq!(body(&a), body(&b));
}

fn field_mut<'a>(value: &'a mut Json, key: &str) -> &'a mut Json {
    let Json::Object(fields) = value else {
        panic!("expected object")
    };
    fields.get_mut(key).unwrap()
}
fn item_mut(value: &mut Json, index: usize) -> &mut Json {
    let Json::Array(items) = value else {
        panic!("expected array")
    };
    &mut items[index]
}

#[test]
fn altered_parent_controls_knots_history_and_invalid_requests_refuse_atomically() {
    let source = interchange::build(&corpus::polygon(
        "square",
        &[[0, 0], [12, 0], [12, 12], [0, 12]],
    ))
    .unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    let edge = &baseline.embedded_edges[0];
    let size = allocated_radius(&baseline, edge);
    let operation = EdgeOperation::Fillet {
        radius_mm: measure(&size),
    };
    let (edited, _) = apply(&prepared, edge, operation).unwrap();
    let mut changed_control = edited.clone();
    let parent = item_mut(
        field_mut(field_mut(&mut changed_control, "body"), "parents"),
        0,
    );
    let coordinate = item_mut(item_mut(field_mut(parent, "controls"), 0), 0);
    *coordinate = number(coordinate.number::<i64>().unwrap() + 1);
    let mut changed_knot = edited.clone();
    let parent = item_mut(
        field_mut(field_mut(&mut changed_knot, "body"), "parents"),
        0,
    );
    let first = item_mut(item_mut(field_mut(parent, "knots"), 0), 0);
    *first = Json::Array(vec![number(1), number(7)]);
    let mut erased_history = edited.clone();
    *field_mut(&mut erased_history, "operations") = Json::Array(Vec::new());
    for tampered in [changed_control, changed_knot, erased_history] {
        let snapshot = tampered.clone();
        assert!(audit_operand(&tampered).is_err());
        match edge_ops::treat_edges(request(&tampered, edge, operation)) {
            EdgeTreatmentOutcome::Refused { previous_model, .. } => {
                assert_eq!(previous_model, snapshot)
            }
            _ => panic!("tampered native operand was accepted"),
        }
    }
    for op in [
        EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: 0,
                denominator: 1,
            },
        },
        EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: 1000,
                denominator: 1,
            },
        },
    ] {
        assert!(apply(&edited, edge, op).is_err());
    }
    let mut unknown = edge.clone();
    unknown.adjacent_design_faces[0] = "unknown design face".into();
    assert!(apply(&edited, &unknown, operation).is_err());
    let mut analysis = request(&edited, edge, operation);
    analysis.regularity = RegularityMode::Analysis;
    match edge_ops::treat_edges(analysis) {
        EdgeTreatmentOutcome::Refused {
            code,
            previous_model,
            ..
        } => {
            assert_eq!(code, RefusalCode::AnalysisModeUnavailable);
            assert_eq!(previous_model, edited);
        }
        _ => panic!("deferred analysis mode was accepted"),
    }
}

#[path = "references/embedded_multilayer_operations.rs"]
mod multilayer_operations;
