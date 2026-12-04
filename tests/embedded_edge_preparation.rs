//! End-to-end preparation witnesses; geometric integration is independent of
//! production constructors and certificates. Refusals remain explicit records.
use num_rational::BigRational;
use num_traits::Zero;
use solidcraft_trivariate::{
    bracket::BracketBlock,
    complex_audit::{audit_complex, require_analysis_regularity},
    constraint_system::Ratio,
    embedded_edge_census::census,
    embedded_edge_prepare::{prepare_embedded_edges, PreparationPolicy, PreparedBody},
    incidence::BlockSide,
    interchange,
    json::{self, object, Json},
    nurbs_body::NurbsBody,
    nurbs_volume::NurbsVolume,
};
use std::collections::{BTreeMap, BTreeSet};

#[path = "references/embedded_edge_corpus.rs"]
mod corpus;
#[path = "references/multiblock_volume.rs"]
mod volume_oracle;

fn text(value: impl ToString) -> Json {
    Json::String(value.to_string())
}
fn number(value: impl ToString) -> Json {
    Json::Number(value.to_string())
}

fn decoded_blocks(view: &Json) -> Vec<BracketBlock> {
    view.field("blocks")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|block| {
            let degrees = block.field("degrees").unwrap().items().unwrap();
            BracketBlock {
                id: block.field("id").unwrap().text().unwrap().to_owned(),
                degrees: std::array::from_fn(|i| degrees[i].number().unwrap()),
                controls: block
                    .field("controls")
                    .unwrap()
                    .items()
                    .unwrap()
                    .iter()
                    .map(|h| {
                        let h = h.items().unwrap();
                        std::array::from_fn(|i| h[i].number().unwrap())
                    })
                    .collect(),
            }
        })
        .collect()
}

fn decoded_faces(view: &Json) -> Vec<(BlockSide, String)> {
    view.field("design_faces")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|face| {
            let side = face.field("side").unwrap().text().unwrap().as_bytes();
            let axis = match side[0] {
                b'u' => 0,
                b'v' => 1,
                b'w' => 2,
                _ => panic!("unknown face axis"),
            };
            (
                BlockSide {
                    block: face.field("block").unwrap().text().unwrap().to_owned(),
                    axis,
                    upper: side[1] == b'1',
                },
                face.field("feature").unwrap().text().unwrap().to_owned(),
            )
        })
        .collect()
}

fn vertical_owners(inventory: &Json) -> BTreeSet<String> {
    inventory
        .field("chains")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .filter(|chain| chain.field("class").unwrap().text().unwrap() == "V")
        .flat_map(|chain| chain.field("segments").unwrap().items().unwrap())
        .flat_map(|segment| segment.field("incident_cells").unwrap().items().unwrap())
        .map(|cell| cell.field("block").unwrap().text().unwrap().to_owned())
        .collect()
}

type ExactPoint = [BigRational; 3];
type CapKey = (Vec<ExactPoint>, ExactPoint);

fn column_owners(source: &Json, vertical: &BTreeSet<String>) -> BTreeSet<String> {
    // Independent geometric closure, without planner assignments or output IDs.
    // The tested legacy corpus stores extrusion in w. Only constant-weight
    // trilinear source cells enter this oracle: corner equality then identifies
    // their full bilinear cap, not merely four samples of a curved surface.
    let mut by_cap: BTreeMap<CapKey, Vec<String>> = BTreeMap::new();
    let mut by_cell: BTreeMap<String, [CapKey; 2]> = BTreeMap::new();
    for cell in decoded_blocks(source) {
        if cell.degrees != [1, 1, 1]
            || cell.controls.len() != 8
            || cell.controls[0][3] <= 0
            || cell.controls.iter().any(|h| h[3] != cell.controls[0][3])
        {
            continue;
        }
        let points = cell
            .controls
            .iter()
            .map(|h| std::array::from_fn(|i| BigRational::new(h[i].into(), h[3].into())))
            .collect::<Vec<ExactPoint>>();
        let delta: ExactPoint = std::array::from_fn(|i| &points[1][i] - &points[0][i]);
        let Some(pivot) = delta.iter().position(|v| !v.is_zero()) else {
            continue;
        };
        if (1..4).any(|corner| {
            (0..3).any(|i| &points[2 * corner + 1][i] - &points[2 * corner][i] != delta[i])
        }) {
            continue;
        }
        // Normalization includes parallel opposite parameter directions and
        // different layer heights, but excludes an axial direction change.
        let direction: ExactPoint = std::array::from_fn(|i| &delta[i] / &delta[pivot]);
        let caps: [CapKey; 2] = std::array::from_fn(|upper| {
            let mut corners = (0..4)
                .map(|i| points[2 * i + upper].clone())
                .collect::<Vec<_>>();
            corners.sort();
            assert!(corners.windows(2).all(|pair| pair[0] != pair[1]));
            (corners, direction.clone())
        });
        for cap in &caps {
            by_cap.entry(cap.clone()).or_default().push(cell.id.clone());
        }
        by_cell.insert(cell.id, caps);
    }
    let mut affected = vertical.clone();
    let mut pending = vertical.iter().cloned().collect::<Vec<_>>();
    while let Some(cell) = pending.pop() {
        let Some(caps) = by_cell.get(&cell) else {
            continue;
        };
        for cap in caps {
            for neighbor in &by_cap[cap] {
                if affected.insert(neighbor.clone()) {
                    pending.push(neighbor.clone());
                }
            }
        }
    }
    affected
}

/// Independent exact oracle: two NURBS volumes with the same domain define
/// the same map. On every span of the union of their knot partitions both
/// are rational polynomial maps, and `x_a w_b - x_b w_a` has degree at most
/// `d_a + d_b` per variable. Agreement of the Euclidean points on a tensor
/// grid of `d_a + d_b + 1` interior values per axis therefore proves identity
/// (uniqueness of polynomial interpolation); this is not sampling.
fn same_map(a: &NurbsVolume, b: &NurbsVolume) -> bool {
    let (Ok(domain), Ok(other)) = (a.domain(), b.domain()) else {
        return false;
    };
    if domain != other {
        return false;
    }
    let value = |r: &Ratio| BigRational::new(r.numerator().into(), r.denominator().into());
    let grids: Vec<Vec<Ratio>> = (0..3)
        .map(|axis| {
            let mut breaks = a.knots[axis]
                .iter()
                .chain(&b.knots[axis])
                .map(value)
                .collect::<Vec<_>>();
            breaks.sort();
            breaks.dedup();
            let count = (a.degrees[axis] + b.degrees[axis] + 1) as i64;
            breaks
                .windows(2)
                .flat_map(|span| {
                    (1..=count).map(move |i| {
                        let t = &span[0]
                            + (&span[1] - &span[0])
                                * BigRational::new(i.into(), (count + 1).into());
                        let n = num_traits::ToPrimitive::to_i128(t.numer()).unwrap();
                        let d = num_traits::ToPrimitive::to_i128(t.denom()).unwrap();
                        Ratio::new(n, d).unwrap()
                    })
                })
                .collect()
        })
        .collect();
    grids[0].iter().all(|u| {
        grids[1].iter().all(|v| {
            grids[2].iter().all(|w| {
                let p = [*u, *v, *w];
                match (a.evaluate(p), b.evaluate(p)) {
                    (Ok(x), Ok(y)) => x.point == y.point,
                    _ => false,
                }
            })
        })
    })
}

/// A parent is either byte-identical or an exact basis enrichment: same id,
/// degrees and knot multiset containing the source ones, and the same map.
fn preserved(before: &NurbsVolume, after: &NurbsVolume) -> Option<bool> {
    if after == before {
        return Some(false);
    }
    let contains = |big: &[Ratio], small: &[Ratio]| {
        let mut big = big.to_vec();
        small.iter().all(|k| {
            big.iter()
                .position(|x| x == k)
                .map(|i| big.remove(i))
                .is_some()
        })
    };
    let refined = after.id == before.id
        && (0..3).all(|axis| {
            after.degrees[axis] >= before.degrees[axis]
                && (after.degrees[axis] > before.degrees[axis]
                    || contains(&after.knots[axis], &before.knots[axis]))
        });
    (refined && same_map(before, after)).then_some(true)
}

struct Preservation {
    vertical_source_parents: usize,
    column_support_parents: usize,
    unchanged_outside_columns: usize,
    unchanged_floor_parents: usize,
    /// Parents outside the columns, or floor parents, whose basis was
    /// enriched with the same exact map (degree elevation, knot insertion).
    enriched_parents: usize,
}

fn check_parents_and_semantics(source: &Json, prepared: &PreparedBody) -> Preservation {
    let before = NurbsBody::from_legacy(source).unwrap();
    let inventory = census(source).unwrap();
    let vertical = vertical_owners(&inventory);
    let affected = column_owners(source, &vertical);
    let floors = before
        .boundary_regions
        .iter()
        .filter(|face| face.lineage.field("role").and_then(Json::text).ok() == Some("pocket_floor"))
        .map(|face| face.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    // Contract revised after the owner's integration of 20ab20a: support
    // bases may be enriched exactly by `floor_basis`; the stored map, the
    // identity and the refined basis are checked by the independent oracle.
    let mut unchanged_outside_columns = 0;
    let mut enriched = BTreeSet::new();
    for parent in &before.parents {
        if !affected.contains(&parent.id) || floors.contains(&parent.id) {
            let after = prepared.body.parent(&parent.id).unwrap();
            match preserved(parent, after) {
                Some(false) => {}
                Some(true) => {
                    enriched.insert(parent.id.clone());
                }
                None => panic!(
                    "persistent parent outside the prepared columns changed its map, identity or basis: {}",
                    parent.id
                ),
            }
            if !affected.contains(&parent.id) {
                unchanged_outside_columns += 1;
            }
        }
    }
    let source_lineages = before
        .boundary_regions
        .iter()
        .map(|f| f.lineage.to_string())
        .collect::<BTreeSet<_>>();
    let result_lineages = prepared
        .body
        .boundary_regions
        .iter()
        .map(|f| f.lineage.to_string())
        .collect::<BTreeSet<_>>();
    assert_eq!(
        source_lineages, result_lineages,
        "source boundary semantics must survive preparation"
    );
    let expected = inventory
        .field("chains")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .filter(|c| c.field("class").unwrap().text().unwrap() == "V")
        .map(|c| {
            (
                c.field("design_faces").unwrap().to_string(),
                c.field("piece_index").unwrap().number::<usize>().unwrap(),
            )
        })
        .collect::<BTreeSet<_>>();
    let actual = prepared
        .body
        .embedded_edges
        .iter()
        .map(|edge| {
            (
                Json::Array(edge.adjacent_design_faces.iter().map(text).collect()).to_string(),
                edge.piece_index,
            )
        })
        .collect();
    assert_eq!(
        expected, actual,
        "all original vertical design edges must be embedded"
    );
    for edge in &prepared.body.embedded_edges {
        for fold in &edge.segments {
            let parent = prepared.body.parent(&fold.parent_id).unwrap();
            assert!(parent.knots[fold.crease_axis].contains(&fold.crease));
            assert!(!fold.source_blocks.is_empty());
        }
    }
    assert!(prepared.report.singular_set_empty);
    Preservation {
        vertical_source_parents: vertical.len(),
        column_support_parents: affected.len() - vertical.len(),
        unchanged_outside_columns,
        unchanged_floor_parents: floors.len(),
        enriched_parents: enriched.len(),
    }
}

fn verify(source: &Json, prepared: &PreparedBody, expected_volume: Option<f64>) -> Json {
    let immutable = prepared.body.clone();
    let preservation = check_parents_and_semantics(source, prepared);
    let structure = prepared.body.validate_structure().unwrap();
    let view = prepared.body.conforming_view().unwrap();
    assert_eq!(
        prepared.body, immutable,
        "temporary extraction changed persistent parents"
    );
    let audit = audit_complex(&decoded_blocks(&view), &decoded_faces(&view)).unwrap();
    require_analysis_regularity(&audit)
        .expect("every prepared span needs strict closed-cube positivity");
    assert!(audit.incidence.collapsed.is_empty());
    assert_eq!(audit.boundary_components, 1);
    let (source_volume, source_min) = volume_oracle::integrate(source, 24);
    let (volume, minimum) = volume_oracle::integrate(&view, 24);
    assert!(source_min > 0.0 && minimum > 0.0);
    let tolerance = 2e-8 + 2e-11 * source_volume.abs();
    assert!(
        (volume - source_volume).abs() <= tolerance,
        "independent volume changed: {source_volume} -> {volume}"
    );
    if let Some(expected) = expected_volume {
        assert!(
            (source_volume - expected).abs() <= tolerance,
            "source oracle disagrees with analytic volume"
        );
        assert!(
            (volume - expected).abs() <= tolerance,
            "prepared oracle disagrees with analytic volume"
        );
    }
    object([
        ("status", text("accepted")),
        ("source_volume", number(source_volume)),
        ("prepared_volume", number(volume)),
        ("volume_tolerance", number(tolerance)),
        ("source_parents", number(prepared.report.source_parents)),
        ("prepared_parents", number(structure.parents)),
        (
            "maximum_stored_weight",
            number(
                prepared
                    .body
                    .parents
                    .iter()
                    .flat_map(|p| &p.controls)
                    .map(|p| p[3])
                    .max()
                    .unwrap(),
            ),
        ),
        (
            "maximum_absolute_stored_coefficient",
            number(
                prepared
                    .body
                    .parents
                    .iter()
                    .flat_map(|p| &p.controls)
                    .flat_map(|p| p.iter())
                    .map(|v| v.unsigned_abs())
                    .max()
                    .unwrap(),
            ),
        ),
        ("extracted_spans", number(structure.spans)),
        (
            "view_cells",
            number(view.field("blocks").unwrap().items().unwrap().len()),
        ),
        ("prepared_edges", number(prepared.report.prepared_edges)),
        ("singular_set_empty", Json::Bool(true)),
        (
            "vertical_source_parents",
            number(preservation.vertical_source_parents),
        ),
        (
            "geometrically_allowed_column_support_parents",
            number(preservation.column_support_parents),
        ),
        (
            "unchanged_parents_outside_columns",
            number(preservation.unchanged_outside_columns),
        ),
        (
            "unchanged_pocket_floor_parents",
            number(preservation.unchanged_floor_parents),
        ),
        (
            "exactly_enriched_parents",
            number(preservation.enriched_parents),
        ),
    ])
}

fn polygon_area(vertices: &Json) -> f64 {
    let p = vertices
        .items()
        .unwrap()
        .iter()
        .map(|v| {
            let v = v.items().unwrap();
            [v[0].number::<f64>().unwrap(), v[1].number::<f64>().unwrap()]
        })
        .collect::<Vec<_>>();
    (0..p.len())
        .map(|i| p[i][0] * p[(i + 1) % p.len()][1] - p[i][1] * p[(i + 1) % p.len()][0])
        .sum::<f64>()
        .abs()
        / 2.0
}

fn analytic_plate_volume(base: &Json, placed: &Json) -> f64 {
    let area = polygon_area(base.field("outer").unwrap().field("vertices").unwrap());
    let h = base.field("height_mm").unwrap().number::<f64>().unwrap();
    let op = &base.field("operations").unwrap().items().unwrap()[0];
    let curve = &op.field("nurbs_entities").unwrap().items().unwrap()[0];
    let controls = curve.field("controls").unwrap().items().unwrap();
    let x = |i: usize| {
        let p = controls[i].items().unwrap();
        p[0].number::<f64>().unwrap() / p[2].number::<f64>().unwrap()
    };
    let radius = (x(0) - x(4)).abs() / 2.0;
    let transform = placed.field("transform").unwrap();
    let rows = transform.field("matrix").unwrap().items().unwrap();
    let m: [[f64; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| rows[i].items().unwrap()[j].number().unwrap())
    });
    let [a, b, c] = m;
    let det = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]);
    let denominator = transform
        .field("denominator")
        .unwrap()
        .number::<f64>()
        .unwrap();
    (area - std::f64::consts::PI * radius * radius) * h * det.abs() / denominator.powi(3)
}

fn save(name: &str, records: &BTreeMap<String, Json>) {
    let path = std::path::Path::new("build/embedded-edge-preparation");
    std::fs::create_dir_all(path).unwrap();
    std::fs::write(path.join(name), Json::Object(records.clone()).to_string()).unwrap();
}

#[test]
fn fifty_multiblock_sources_prepare_with_unchanged_material_and_neighbors() {
    let mut records = BTreeMap::new();
    let mut refused = Vec::new();
    for (name, base, recipe) in corpus::multiblock() {
        eprintln!("native preparation: {name}");
        let source = interchange::build(&recipe).unwrap();
        let immutable = source.clone();
        let result = match prepare_embedded_edges(&source, &PreparationPolicy::default()) {
            Ok(prepared) => verify(
                &source,
                &prepared,
                Some(analytic_plate_volume(&base, &recipe)),
            ),
            Err(error) => {
                refused.push(format!("{name}: {error:?}"));
                object([
                    ("status", text("refused")),
                    ("reason", text(format!("{error:?}"))),
                ])
            }
        };
        assert_eq!(source, immutable);
        records.insert(name, result);
        save("multiblock-50.json", &records);
    }
    assert!(
        refused.is_empty(),
        "required generated sources refused:\n{}",
        refused.join("\n")
    );
    assert_eq!(records.len(), 50);
}

#[test]
fn generated_collar_storage_regression_preserves_material_and_neighbors() {
    let (_, base, recipe) = corpus::multiblock().remove(2);
    let source = interchange::build(&recipe).unwrap();
    let prepared = prepare_embedded_edges(&source, &PreparationPolicy::default()).unwrap();
    let report = verify(
        &source,
        &prepared,
        Some(analytic_plate_volume(&base, &recipe)),
    );
    let path = std::path::Path::new("build/embedded-edge-preparation");
    std::fs::create_dir_all(path).unwrap();
    std::fs::write(path.join("seed02-compact-native.json"), report.to_string()).unwrap();
    std::fs::write(
        path.join("seed02-compact-body.json"),
        prepared.body.to_json().to_string(),
    )
    .unwrap();
}

#[test]
fn generated_collar_residual_storage_regression_preserves_material_and_neighbors() {
    let (_, base, recipe) = corpus::multiblock().remove(5);
    let source = interchange::build(&recipe).unwrap();
    let prepared = prepare_embedded_edges(&source, &PreparationPolicy::default()).unwrap();
    let report = verify(
        &source,
        &prepared,
        Some(analytic_plate_volume(&base, &recipe)),
    );
    let path = std::path::Path::new("build/embedded-edge-preparation");
    std::fs::create_dir_all(path).unwrap();
    std::fs::write(path.join("seed05-dyadic-native.json"), report.to_string()).unwrap();
    std::fs::write(
        path.join("seed05-dyadic-body.json"),
        prepared.body.to_json().to_string(),
    )
    .unwrap();
}

#[test]
fn square_t2_uses_five_logical_parents_under_rigid_placements() {
    let base = corpus::polygon("square", &[[0, 0], [12, 0], [12, 12], [0, 12]]);
    for rotation in 0..6 {
        let source =
            interchange::build(&corpus::placed(base.clone(), rotation, 2, [-7, 11, 5])).unwrap();
        let before = source.clone();
        let prepared = prepare_embedded_edges(&source, &PreparationPolicy::default()).unwrap();
        verify(&source, &prepared, Some(12.0 * 12.0 * 8.0 * 8.0));
        assert_eq!(prepared.report.diamond_templates, 1);
        assert_eq!(prepared.body.parents.len(), 5);
        assert_eq!(prepared.body.embedded_edges.len(), 4);
        assert_eq!(source, before);
    }
}

#[test]
fn all_thirty_named_sources_prepare_without_refusals() {
    let mut records = BTreeMap::new();
    let mut required_refusals = Vec::new();
    for (name, recipe) in corpus::named() {
        eprintln!("named native preparation: {name}");
        let source = interchange::build(&recipe).unwrap();
        let immutable = source.clone();
        let result = match prepare_embedded_edges(&source, &PreparationPolicy::default()) {
            Ok(prepared) => verify(&source, &prepared, None),
            Err(error) => {
                required_refusals.push(format!("{name}: {error:?}"));
                object([
                    ("status", text("refused")),
                    ("reason", text(format!("{error:?}"))),
                ])
            }
        };
        assert_eq!(source, immutable);
        records.insert(name, result);
        save("named-30.json", &records);
    }
    assert!(
        required_refusals.is_empty(),
        "required named sources refused:\n{}",
        required_refusals.join("\n")
    );
    assert_eq!(records.len(), 30);
}

#[test]
fn invalid_preparation_parameters_refuse_atomically() {
    let source = interchange::build(&corpus::polygon(
        "square",
        &[[0, 0], [12, 0], [12, 12], [0, 12]],
    ))
    .unwrap();
    let before = source.clone();
    let mut policy = PreparationPolicy::default();
    policy.diamond_half_diagonal = Ratio::zero();
    assert!(prepare_embedded_edges(&source, &policy).is_err());
    assert_eq!(source, before);
}

#[test]
fn prepared_plate_exports_real_step_and_native_parent_evidence() {
    let recipe = corpus::plate(40, 40, 12, [20, 20], 5, "step-stock");
    let source = interchange::build(&recipe).unwrap();
    let prepared = prepare_embedded_edges(&source, &PreparationPolicy::default()).unwrap();
    let expected = (40.0 * 40.0 - std::f64::consts::PI * 5.0 * 5.0) * 12.0;
    let result = verify(&source, &prepared, Some(expected));
    let immutable = prepared.body.clone();
    let source_body = NurbsBody::from_legacy(&source).unwrap();
    let source_step = source_body.export_step().unwrap();
    let prepared_step = prepared.body.export_step().unwrap();
    assert_eq!(prepared.body, immutable);
    let path = std::path::Path::new("build/embedded-edge-preparation/step");
    std::fs::create_dir_all(path).unwrap();
    for (name, data) in [
        ("source.step", source_step),
        ("prepared.step", prepared_step),
        ("source-legacy.json", source.to_string()),
        (
            "source.json",
            source_body.conforming_view().unwrap().to_string(),
        ),
        ("prepared-body.json", prepared.body.to_json().to_string()),
        (
            "prepared.json",
            prepared.body.conforming_view().unwrap().to_string(),
        ),
        ("native-verification.json", result.to_string()),
        (
            "analytic.json",
            object([
                ("expected_volume_mm3", number(expected)),
                (
                    "bounds_mm",
                    Json::Array([0, 40, 0, 40, 0, 12].into_iter().map(number).collect()),
                ),
            ])
            .to_string(),
        ),
    ] {
        std::fs::write(path.join(name), data).unwrap();
    }
}

/// The enrichment oracle accepts an exact basis refinement and rejects a
/// refinement whose map was changed by moving one control point.
#[test]
fn enrichment_oracle_separates_refinement_from_changed_maps() {
    let source = interchange::build(&json::parse(
        r#"{"family":"sketch_layers_v2","base_operation_id":"oracle-op","outer":{"id":"oracle-outline","vertices":[[0,0],[12,0],[12,9],[0,9]],"entity_ids":["e0","e1","e2","e3"]},"operations":[],"height_mm":5}"#,
    )
    .unwrap())
    .unwrap();
    let before = NurbsBody::from_legacy(&source).unwrap().parents[0].clone();
    let refined = before
        .elevate_degree(0, 2)
        .and_then(|p| p.insert_knot(0, Ratio::new(1, 3).unwrap(), 1))
        .and_then(|p| p.insert_knot(2, Ratio::new(2, 5).unwrap(), 1))
        .unwrap();
    assert_eq!(preserved(&before, &before), Some(false));
    assert_eq!(preserved(&before, &refined), Some(true));
    let mut moved = refined.clone();
    let middle = moved.controls.len() / 2;
    moved.controls[middle][0] += moved.controls[middle][3];
    assert_eq!(preserved(&before, &moved), None);
}
