//! Regression for independently prepared axial traces. Source recipes are
//! retained under solidcraft_direct_records; the old planner refuses all
//! twelve named pocket witnesses with exterior-material coverage mismatch.
use num_rational::BigRational as Q;
use num_traits::Zero;
use solidcraft_trivariate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    embedded_edge_census::census,
    embedded_edge_prepare::{
        prepare_embedded_edges, PreparationError, PreparationPolicy, PreparedBody,
    },
    incidence::{enumerate_faces, BlockSide, Orientation},
    interchange,
    json::{self, object, Json},
    nurbs_body::NurbsBody,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
};
use std::collections::{BTreeMap, BTreeSet};

type Point = [Q; 3];
type EdgeKey = (String, usize, [Point; 2]);

fn q(n: i128) -> Q {
    Q::from_integer(n.into())
}
fn point(row: &Json) -> Point {
    let h = row.items().unwrap();
    let w: i128 = h[3].number().unwrap();
    std::array::from_fn(|a| Q::new(h[a].number::<i128>().unwrap().into(), w.into()))
}
fn key(a: Point, b: Point) -> [Point; 2] {
    let mut points = [a, b];
    points.sort();
    points
}

fn expected_edges(source: &Json) -> BTreeSet<EdgeKey> {
    let inventory = census(source).unwrap();
    let mut edges = BTreeSet::new();
    let origin = source
        .field("frame_origin_z_mm")
        .ok()
        .and_then(|v| v.number::<i128>().ok())
        .unwrap_or(0);
    for chain in inventory.field("chains").unwrap().items().unwrap() {
        if chain.field("class").unwrap().text().unwrap() != "V" {
            continue;
        }
        for segment in chain.field("segments").unwrap().items().unwrap() {
            let points = segment
                .field("endpoints_homogeneous")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(|p| {
                    let mut p = point(p);
                    p[2] += q(origin);
                    p
                })
                .collect::<Vec<_>>();
            edges.insert((
                chain.field("design_faces").unwrap().to_string(),
                chain.field("piece_index").unwrap().number().unwrap(),
                key(points[0].clone(), points[1].clone()),
            ));
        }
    }
    edges
}

fn prepared_edges(body: &NurbsBody) -> BTreeSet<EdgeKey> {
    let mut edges = BTreeSet::new();
    for edge in &body.embedded_edges {
        let pair = Json::Array(
            edge.adjacent_design_faces
                .iter()
                .cloned()
                .map(Json::String)
                .collect(),
        )
        .to_string();
        for segment in &edge.segments {
            let parent = body.parent(&segment.parent_id).unwrap();
            let domain = parent.domain().unwrap();
            let mut at = domain.map(|v| v[0]);
            at[segment.crease_axis] = segment.crease;
            at[segment.outer_axis] = domain[segment.outer_axis][usize::from(segment.outer_upper)];
            let mut knots = parent.knots[segment.axial_axis].clone();
            knots.sort_by(|a, b| a.cmp_value(b));
            knots.dedup();
            for interval in knots.windows(2) {
                let mut end = at;
                at[segment.axial_axis] = interval[0];
                end[segment.axial_axis] = interval[1];
                edges.insert((
                    pair.clone(),
                    edge.piece_index,
                    key(
                        parent.evaluate(at).unwrap().point,
                        parent.evaluate(end).unwrap().point,
                    ),
                ));
            }
        }
    }
    edges
}

fn cross(a: &Point, b: &Point) -> Point {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}
fn dot(a: &Point, b: &Point) -> Q {
    (0..3).map(|i| &a[i] * &b[i]).sum()
}

fn layer_planes(body: &NurbsBody, normal: &Point) -> BTreeSet<Q> {
    body.parents
        .iter()
        .flat_map(|p| p.extract_bezier().unwrap())
        .flat_map(|cell| {
            [0, cell.block.degrees[2]].map(|i| {
                let h = cell.block.controls[i];
                dot(
                    normal,
                    &std::array::from_fn(|a| Q::new(h[a].into(), h[3].into())),
                )
            })
        })
        .collect()
}

/// Divergence theorem on planar quadrilateral faces. This uses only physical
/// corner coordinates, not production volume/certificate/quadrature code.
fn volume(model: &Json) -> Q {
    let blocks = model.field("blocks").unwrap().items().unwrap();
    let mut total = Q::zero();
    for face in model.field("design_faces").unwrap().items().unwrap() {
        let id = face.field("block").unwrap().text().unwrap();
        let block = blocks
            .iter()
            .find(|b| b.field("id").unwrap().text().unwrap() == id)
            .unwrap();
        let degree = block
            .field("degrees")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|v| v.number::<usize>().unwrap())
            .collect::<Vec<_>>();
        let side = face.field("side").unwrap().text().unwrap().as_bytes();
        let normal = match side[0] {
            b'u' => 0,
            b'v' => 1,
            _ => 2,
        };
        let upper = side[1] == b'1';
        let axes = (0..3).filter(|a| *a != normal).collect::<Vec<_>>();
        let mut points = Vec::new();
        for corner in [[0, 0], [1, 0], [1, 1], [0, 1]] {
            let mut at = [0; 3];
            at[normal] = usize::from(upper) * degree[normal];
            for i in 0..2 {
                at[axes[i]] = corner[i] * degree[axes[i]];
            }
            let index = (at[0] * (degree[1] + 1) + at[1]) * (degree[2] + 1) + at[2];
            points.push(point(
                &block.field("controls").unwrap().items().unwrap()[index],
            ));
        }
        if !(upper ^ (normal == 1)) {
            points.reverse();
        }
        for [a, b, c] in [[0, 1, 2], [0, 2, 3]] {
            total += dot(&points[a], &cross(&points[b], &points[c]));
        }
    }
    total / q(6)
}

fn verify(source: &Json, prepared: &PreparedBody) -> Q {
    let before = NurbsBody::from_legacy(source).unwrap();
    let floors = before
        .boundary_regions
        .iter()
        .filter(|f| {
            f.lineage.field("role").ok().and_then(|v| v.text().ok()) == Some("pocket_floor")
        })
        .map(|f| f.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    assert!(!floors.is_empty());
    for id in floors {
        let source_parent = before.parent(&id).unwrap();
        let prepared_parent = prepared.body.parent(&id).unwrap();
        for axis in 0..3 {
            for upper in [false, true] {
                VolumeInterface {
                    first: BoundaryRegion::whole(source_parent, axis, upper).unwrap(),
                    second: BoundaryRegion::whole(prepared_parent, axis, upper).unwrap(),
                    orientation: Orientation {
                        swap: false,
                        flip_first: false,
                        flip_second: false,
                    },
                }
                .compare(source_parent, prepared_parent)
                .unwrap_or_else(|error| {
                    panic!(
                        "floor parent boundary changed: {id} axis {axis} upper {upper}: {error:?}"
                    )
                });
            }
        }
    }
    let first = &before.parents[0];
    let evaluation = first
        .evaluate(first.domain().unwrap().map(|v| v[0]))
        .unwrap();
    let normal = cross(&evaluation.derivatives[0], &evaluation.derivatives[1]);
    assert_eq!(
        layer_planes(&before, &normal),
        layer_planes(&prepared.body, &normal)
    );
    assert_eq!(
        expected_edges(source),
        prepared_edges(&prepared.body),
        "preparation must neither lose a real segment nor extend a pocket crease below its floor"
    );
    let semantics = |body: &NurbsBody| {
        body.boundary_regions
            .iter()
            .map(|f| {
                (
                    f.feature.clone(),
                    f.lineage.to_string(),
                    f.metadata.to_string(),
                )
            })
            .collect::<BTreeSet<_>>()
    };
    assert_eq!(semantics(&before), semantics(&prepared.body));
    assert!(prepared.report.axial_template_copies > 0);
    assert!(prepared.report.axial_reused_source_cells > 0);
    assert!(prepared.report.singular_set_empty);
    let saved = prepared.body.to_json().to_string();
    let view = prepared.body.conforming_view().unwrap();
    let result_volume = volume(&view);
    assert_eq!(
        volume(source),
        result_volume,
        "exact independent material volume"
    );
    assert_eq!(prepared.body.to_json().to_string(), saved);
    result_volume
}

fn named() -> Vec<(String, Json)> {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/solidcraft_direct_records/vrep_evidence");
    let mut paths = std::fs::read_dir(root)
        .unwrap()
        .map(|p| p.unwrap().path())
        .collect::<Vec<_>>();
    paths.sort();
    paths
        .into_iter()
        .filter_map(|path| {
            let name = path.file_name().unwrap().to_str().unwrap().to_owned();
            if !name.starts_with("v2_rectangle_blind_pocket")
                && !name.starts_with("v2_two_through_holes_and_pocket")
            {
                return None;
            }
            Some((
                name,
                json::parse(&std::fs::read_to_string(path.join("recipe.json")).unwrap()).unwrap(),
            ))
        })
        .collect()
}

#[test]
fn twelve_multilayer_pockets_keep_floors_layers_and_real_edge_segments() {
    let cases = named();
    assert_eq!(cases.len(), 12);
    let mut records = BTreeMap::new();
    for (name, recipe) in cases {
        eprintln!("coherent axial preparation: {name}");
        let source = interchange::build(&recipe).unwrap();
        let saved = source.to_string();
        let prepared = prepare_embedded_edges(&source, &PreparationPolicy::default())
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        verify(&source, &prepared);
        let step = prepared.body.export_step().unwrap();
        assert_eq!(step.matches("CLOSED_SHELL").count(), 1);
        assert_eq!(step.matches("MANIFOLD_SOLID_BREP").count(), 1);
        assert_eq!(source.to_string(), saved);
        records.insert(name, Json::String(format!("{:?}", prepared.report)));
        std::fs::create_dir_all("build/embedded-edge-axial").unwrap();
        std::fs::write(
            "build/embedded-edge-axial/named-12.json",
            Json::Object(records.clone()).to_string(),
        )
        .unwrap();
    }
}

fn placed(source: Json, rotation: usize, scale: i64, shift: [i64; 3]) -> Json {
    let rotations = [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
        [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
        [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
        [[1, 0, 0], [0, 0, -1], [0, 1, 0]],
    ];
    let matrix = rotations[rotation].map(|row| row.map(|n| n * scale));
    json::parse(&format!(r#"{{"family":"affine_image_v1","source":{source},"transform":{{"matrix":{matrix:?},"translation":{shift:?},"denominator":1}}}}"#)).unwrap()
}

#[test]
fn fifty_generated_axial_columns_are_invariant_under_proper_placements() {
    let mut state = 0xa71a_1c01_2026_1201_u64;
    let mut next = |limit| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 33) % limit) as i64
    };
    for seed in 0..50 {
        let (w, h, d, f) = (24 + next(9), 24 + next(9), 12 + next(7), 4 + next(5));
        let (x, y) = (6 + next(3), 6 + next(3));
        let (u, v) = (w - 6 - next(3), h - 6 - next(3));
        let recipe=json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"stock-{seed}","outer":{{"id":"outline","vertices":[[0,0],[{w},0],[{w},{h}],[0,{h}]],"entity_ids":["a","b","c","d"]}},"operations":[{{"id":"pocket","operation_id":"cut-{seed}","operation":"remove","z_interval_mm":[{f},{d}],"vertices":[[{x},{y}],[{u},{y}],[{u},{v}],[{x},{v}]],"entity_ids":["e","f","g","h"]}}],"height_mm":{d}}}"#)).unwrap();
        let scale = 1 + next(3);
        let shift = [next(31) - 15, next(31) - 15, next(31) - 15];
        let source = interchange::build(&placed(recipe, seed % 6, scale, shift)).unwrap();
        let saved = source.to_string();
        let prepared = prepare_embedded_edges(&source, &PreparationPolicy::default())
            .unwrap_or_else(|e| panic!("seed {seed}: {e:?}"));
        let actual_volume = verify(&source, &prepared);
        assert_eq!(source.to_string(), saved);
        assert_eq!(
            actual_volume,
            q(i128::from(
                (w * h * d - (u - x) * (v - y) * (d - f)) * scale.pow(3)
            ))
        );
        eprintln!("coherent generated axial preparation: {seed}");
    }
}

#[test]
fn invalid_preparation_parameters_leave_multilayer_input_unchanged() {
    let source = interchange::build(&named()[0].1).unwrap();
    let saved = source.to_string();
    let mut policy = PreparationPolicy::default();
    policy.collar_clearance_fraction = Ratio::zero();
    assert!(prepare_embedded_edges(&source, &policy).is_err());
    assert_eq!(source.to_string(), saved);
}

fn partial_fan_source() -> Json {
    let cell = |id: &str, quad: [[i64; 2]; 4], z: i64, height: i64| BracketBlock {
        id: id.into(),
        degrees: [1; 3],
        controls: [0, 3, 1, 2]
            .into_iter()
            .flat_map(|i| [z, z + height].map(|w| [quad[i][0], quad[i][1], w, 1]))
            .collect(),
    };
    let first = [[0, 0], [2, 0], [2, 1], [1, 1]];
    let second = [[0, 0], [1, 1], [1, 2], [0, 2]];
    let blocks = [
        cell("lower-a", first, 0, 3),
        cell("lower-b", second, 0, 3),
        cell("upper-a", first, 3, 2),
    ];
    let incidence = enumerate_faces(&blocks).unwrap();
    let s = |v: &str| Json::String(v.into());
    let n = |v: i64| Json::Number(v.to_string());
    let side = |v: &BlockSide| format!("{}{}", ["u", "v", "w"][v.axis], usize::from(v.upper));
    let side_json = |v: &BlockSide| Json::Array(vec![s(&v.block), s(&side(v))]);
    let faces = incidence
        .exterior
        .iter()
        .map(|f| {
            let entity = format!("{}:{}", f.block, side(f));
            let role = if f.axis == 2 {
                if f.upper {
                    "cap_end"
                } else {
                    "cap_start"
                }
            } else {
                "lateral"
            };
            object([
                ("block", s(&f.block)),
                ("side", s(&side(f))),
                ("feature", s(&entity)),
                (
                    "lineage",
                    object([
                        ("operation_id", s(&entity)),
                        ("role", s(role)),
                        ("sketch_entity_id", s(&entity)),
                    ]),
                ),
            ])
        })
        .collect();
    object([
        (
            "blocks",
            Json::Array(
                blocks
                    .iter()
                    .map(|b| {
                        object([
                            ("id", s(&b.id)),
                            ("degrees", Json::Array(vec![n(1); 3])),
                            (
                                "controls",
                                Json::Array(
                                    b.controls
                                        .iter()
                                        .map(|p| Json::Array(p.iter().copied().map(n).collect()))
                                        .collect(),
                                ),
                            ),
                        ])
                    })
                    .collect(),
            ),
        ),
        ("design_faces", Json::Array(faces)),
        (
            "topology",
            object([
                (
                    "exterior",
                    Json::Array(incidence.exterior.iter().map(side_json).collect()),
                ),
                (
                    "interfaces",
                    Json::Array(
                        incidence
                            .interfaces
                            .iter()
                            .map(|i| {
                                object([
                                    ("first", side_json(&i.first)),
                                    ("second", side_json(&i.second)),
                                    (
                                        "orientation",
                                        object([
                                            ("swap", Json::Bool(i.orientation.swap)),
                                            ("flip_first", Json::Bool(i.orientation.flip_first)),
                                            ("flip_second", Json::Bool(i.orientation.flip_second)),
                                        ]),
                                    ),
                                ])
                            })
                            .collect(),
                    ),
                ),
            ]),
        ),
    ])
}

#[test]
fn partial_material_fan_continuation_refuses_a_valid_native_body_atomically() {
    let source = partial_fan_source();
    NurbsBody::from_legacy(&source).expect("valid source complex before attempted preparation");
    assert!(!expected_edges(&source).is_empty());
    let saved = source.to_string();
    let error = prepare_embedded_edges(&source, &PreparationPolicy::default()).unwrap_err();
    assert!(
        matches!(error,PreparationError::UnsupportedPrism(ref reason)
        if reason.contains("only part") || reason.contains("complete material fan")),
        "{error:?}"
    );
    assert_eq!(source.to_string(), saved);
}
