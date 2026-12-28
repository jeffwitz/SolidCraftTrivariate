//! Independent section, side ownership and capacity regressions for the
//! explicit compact polygon planner. Nothing here is an analysis admission test.
use solidcraft_trivariate::{
    interchange::{audit, build as compile, plan_sketch as plan},
    json::{parse, Json},
};
use std::collections::{BTreeMap, BTreeSet};

type Point = [i64; 2];
const HISTORICAL: &str =
    include_str!("../docs/results/planar-external-review/inputs/two_triangles.recipe.json");
const PLATE: [Point; 4] = [[0, 0], [120, 0], [120, 80], [0, 80]];
const CUTS: [[Point; 3]; 2] = [
    [[53, 44], [23, 53], [29, 23]],
    [[92, 57], [67, 37], [96, 26]],
];

fn request(recipe: &Json) -> Json {
    let mut j = recipe.clone();
    if j.field("partition_strategy").is_err() {
        change(&mut j, "partition_strategy", Json::String("compact".into()));
    }
    j
}
fn build(recipe: &Json) -> Result<Json, &'static str> {
    compile(&request(recipe))
}
fn plan_sketch(recipe: &Json) -> Result<Json, &'static str> {
    plan(&request(recipe))
}
#[test]
fn original_and_compact_replay_side_by_side() {
    let r = parse(HISTORICAL).unwrap();
    let a = compile(&r).unwrap();
    let b = build(&r).unwrap();
    assert_ne!(method(&a), method(&b));
    assert_eq!(
        audit(&a).unwrap().field("volume_exact_mm3").unwrap(),
        audit(&b).unwrap().field("volume_exact_mm3").unwrap()
    );
    assert_eq!(a, compile(&r).unwrap());
    let mut forged = b;
    change(
        &mut forged,
        "partition_strategy",
        Json::String("automatic".into()),
    );
    assert!(audit(&forged).is_err());
}
fn text<'a>(j: &'a Json, field: &str) -> &'a str {
    j.field(field).unwrap().text().unwrap()
}
fn array<'a>(j: &'a Json, field: &str) -> &'a [Json] {
    j.field(field).unwrap().items().unwrap()
}
fn change(j: &mut Json, field: &str, value: Json) {
    let Json::Object(map) = j else {
        panic!("expected object")
    };
    map.insert(field.into(), value);
}
fn method(model: &Json) -> &str {
    text(model.field("partition_plan").unwrap(), "method")
}

fn typed(outline: &[Point], cuts: [&[Point]; 2], height: i64) -> Json {
    let ring = |i: usize, pts: &[Point]| {
        let ids = (0..pts.len())
            .map(|k| format!("e{i}-{k}"))
            .collect::<Vec<_>>();
        let op = if i == 0 {
            String::new()
        } else {
            format!(
                r#", "operation":"remove", "operation_id":"tool-{i}", "z_interval_mm":[0,{height}]"#
            )
        };
        format!(r#"{{"id":"ring-{i}", "vertices":{pts:?}, "entity_ids":{ids:?}{op}}}"#)
    };
    parse(&format!(r#"{{"family":"sketch_layers_v2","height_mm":{height},"base_operation_id":"base","outer":{},"operations":[{},{}]}}"#, ring(0,outline),ring(1,cuts[0]),ring(2,cuts[1]))).unwrap()
}
fn area2(pts: &[Point]) -> i64 {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(p, q)| p[0] * q[1] - p[1] * q[0])
        .sum::<i64>()
        .abs()
}
fn segment(a: Point, b: Point) -> [Point; 2] {
    [a.min(b), a.max(b)]
}

// Independent closed-domain bound for an unshifted prism. For the planar
// bilinear derivative A, both ||A||²_F and ||A||₂ are convex, while det A is
// affine and positive. Bounds on their ratios to det A extend from corners.
// Compare kappa(A), sigma_max(A)/h and h/sigma_min(A) by integer products.
fn check_stretch(q: [Point; 4], h: i64, limit: i128) {
    let h = i128::from(h);
    for i in 0..4 {
        let side = |j: usize| [0, 1].map(|k| i128::from(q[j % 4][k] - q[i][k]));
        let ([x, y], [u, v]) = (side(i + 1), side(i + 3));
        let d = x * v - y * u;
        let s = x * x + y * y + u * u + v * v;
        assert!(d > 0 && s * limit <= d * (limit * limit + 1));
        // Largest eigenvalue of A^T A <= n/m, checked without a square root.
        for (n, m) in [((h * limit).pow(2), 1), ((d * limit).pow(2), h * h)] {
            assert!(2 * n >= s * m && n * (n - s * m) + (d * m).pow(2) >= 0);
        }
    }
}

// Read the actual bottom of every trilinear block without using the kernel's
// corner traversal or its incidence decoder. All inputs below have integral
// midpoints. Each interior trace must occur twice, with opposite directions.
fn independent_traces(model: &Json, outline: &[Point; 4], cuts: &[[Point; 3]; 2], h: i64) {
    let mut boundary = BTreeMap::new();
    let mut area = 0;
    for block in array(model, "blocks") {
        let controls = array(block, "controls");
        assert_eq!(controls.len(), 8);
        assert!(controls
            .iter()
            .all(|p| p.items().unwrap()[3] == controls[0].items().unwrap()[3]));
        let read = |i: usize| {
            let get = |j: usize| {
                let a = controls[j].items().unwrap();
                [0, 1, 2, 3].map(|k| a[k].number::<i64>().unwrap())
            };
            let [x, y, z, w] = get(i);
            assert_eq!(z, 0);
            assert!(w > 0 && x % w == 0 && y % w == 0);
            assert_eq!(get(i + 1), [x, y, h * w, w]);
            [x / w, y / w]
        };
        let q = [0, 4, 6, 2].map(read);
        check_stretch(q, h, 50);
        area += area2(&q);
        for i in 0..4 {
            let [a, b, c] = [q[i], q[(i + 1) % 4], q[(i + 2) % 4]];
            assert!((b[0] - a[0]) * (c[1] - a[1]) > (b[1] - a[1]) * (c[0] - a[0]));
            boundary
                .entry(segment(a, b))
                .or_insert_with(Vec::new)
                .push((a, b));
        }
    }
    let expected = area2(outline) - area2(&cuts[0]) - area2(&cuts[1]);
    assert_eq!(area, expected);
    for i in 0..4 {
        let (a, b) = (outline[i], outline[(i + 1) % 4]);
        if i % 2 == 0 {
            let p = [0, 1].map(|k| (a[k] + b[k]) / 2);
            for (s, t) in [(a, p), (p, b)] {
                assert_eq!(boundary.remove(&segment(s, t)).unwrap(), [(s, t)]);
            }
        } else {
            assert_eq!(boundary.remove(&segment(a, b)).unwrap(), [(a, b)]);
        }
    }
    for cut in cuts {
        for i in 0..3 {
            let (a, b) = (cut[i], cut[(i + 1) % 3]);
            assert_eq!(boundary.remove(&segment(a, b)).unwrap(), [(b, a)]);
        }
    }
    assert_eq!(boundary.len(), 8);
    for edges in boundary.values() {
        assert_eq!(edges.len(), 2);
        assert_eq!(edges[0], (edges[1].1, edges[1].0));
    }
}

fn wall_labels(model: &Json, cuts: &[[Point; 3]; 2]) {
    let mut walls = BTreeSet::new();
    let mut bridge = BTreeSet::new();
    for face in array(model, "design_faces") {
        let line = face.field("lineage").unwrap();
        if text(line, "role") != "through_wall" {
            continue;
        }
        let id = text(line, "sketch_entity_id");
        let (i, k) = (1usize..=2)
            .flat_map(|i| (0..3).map(move |k| (i, k)))
            .find(|(i, k)| id == format!("e{i}-{k}"))
            .unwrap();
        assert_eq!(text(line, "operation_id"), format!("tool-{i}"));
        assert!(walls.insert(id));
        let name = text(face, "block");
        if matches!((i, k), (1, 2) | (2, 0)) {
            bridge.insert(name);
        }
        let b = array(model, "blocks")
            .iter()
            .find(|b| text(b, "id") == name)
            .unwrap();
        let [a, b] = match text(face, "side") {
            "u0" => [0, 2],
            "u1" => [4, 6],
            "v0" => [0, 4],
            "v1" => [2, 6],
            _ => panic!("hole on cap"),
        }
        .map(|ix: usize| {
            let a = array(b, "controls")[ix].items().unwrap();
            [0, 1].map(|j| a[j].number::<i64>().unwrap() / a[3].number::<i64>().unwrap())
        });
        assert_eq!(
            segment(a, b),
            segment(cuts[i - 1][k], cuts[i - 1][(k + 1) % 3])
        );
    }
    assert_eq!(walls.len(), 6);
    assert_eq!(bridge.len(), 1);
}
fn check(outline: [Point; 4], cuts: [[Point; 3]; 2], h: i64) {
    let recipe = typed(&outline, [&cuts[0], &cuts[1]], h);
    let model = build(&recipe).unwrap();
    assert_eq!(method(&model), "facing_edge_ring");
    assert_eq!(array(&model, "blocks").len(), 7);
    let reopened = parse(&model.to_string()).unwrap();
    let report = audit(&reopened).unwrap();
    let volume = (area2(&outline) - area2(&cuts[0]) - area2(&cuts[1])) * h / 2;
    assert_eq!(
        report.field("volume_exact_mm3").unwrap().to_string(),
        format!("[{volume},1]")
    );
    independent_traces(&reopened, &outline, &cuts, h);
    wall_labels(&reopened, &cuts);
}
#[test]
fn fifty_moving_pairs_and_similarity_copies() {
    let mut seed = 0x4652414d45u64;
    let mut jitter = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % 5) as i64 - 2
    };
    let transform = |[x, y]: Point| [177 - 2 * y, 2 * x - 145];
    for i in 0..=50 {
        let mut cuts = CUTS;
        if i > 0 {
            for v in cuts.iter_mut().flatten().flatten() {
                *v += jitter();
            }
        }
        check(PLATE, cuts, 20);
        check(PLATE.map(transform), cuts.map(|c| c.map(transform)), 40);
    }
}

#[test]
fn original_input_and_assembled_wall_ownership() {
    let r = parse(HISTORICAL).unwrap();
    let m = build(&r).unwrap();
    assert_eq!(
        m.field("partition_plan").unwrap(),
        &plan_sketch(&r).unwrap()
    );
    assert_eq!(method(&m), "facing_edge_ring");
    assert_eq!(array(&m, "blocks").len(), 7);
    independent_traces(&m, &PLATE, &CUTS, 20);
    for mode in ["assemble", "optimize"] {
        let mut r = typed(&PLATE, [&CUTS[0], &CUTS[1]], 20);
        change(&mut r, "nurbs_partition", Json::String(mode.into()));
        let mut m = build(&r).unwrap();
        audit(&m).unwrap();
        wall_labels(&m, &CUTS);
        assert_eq!(array(&m, "nurbs_patches").len(), 5);
        let Json::Object(ref mut obj) = m else {
            unreachable!()
        };
        let Json::Array(faces) = obj.get_mut("design_faces").unwrap() else {
            unreachable!()
        };
        let side = faces
            .iter_mut()
            .find(|f| {
                f.field("lineage")
                    .unwrap()
                    .field("sketch_entity_id")
                    .is_ok_and(|j| j.text() == Ok("e1-2"))
            })
            .unwrap();
        let mut line = side.field("lineage").unwrap().clone();
        change(&mut line, "sketch_entity_id", Json::String("e2-0".into()));
        change(side, "lineage", line);
        assert_eq!(audit(&m), Err("sketch_partition_replay_mismatch"));
    }
}

#[test]
fn mixed_polygons_and_orientation_do_not_depend_on_the_triangle_count() {
    let mut left = vec![[53, 44], [23, 53], [22, 36], [29, 23]];
    let right = vec![[92, 57], [67, 37], [96, 26], [99, 42]];
    for k in [3, 4] {
        let mut other = right[..k].to_vec();
        for turn in [false, true] {
            let f = |[x, y]: Point| {
                if turn {
                    [177 - 2 * y, 2 * x - 145]
                } else {
                    [x, y]
                }
            };
            if turn {
                left.reverse();
                other.rotate_left(1);
            }
            let (a, b) = (
                left.iter().copied().map(f).collect::<Vec<_>>(),
                other.iter().copied().map(f).collect::<Vec<_>>(),
            );
            let h = if turn { 40 } else { 20 };
            let outer = PLATE.map(f);
            let m = build(&typed(&outer, [&a, &b], h)).unwrap();
            assert_eq!(method(&m), "facing_edge_ring");
            assert_eq!(array(&m, "blocks").len(), 1 + a.len() + b.len());
            let r = audit(&m).unwrap();
            let volume = (area2(&outer) - area2(&a) - area2(&b)) * h / 2;
            assert_eq!(
                r.field("volume_exact_mm3").unwrap().to_string(),
                format!("[{volume},1]")
            );
        }
    }
}

#[test]
fn guides_floors_and_explicit_partitions_are_not_discarded() {
    let mut guide = parse(HISTORICAL).unwrap();
    change(
        &mut guide,
        "construction",
        parse(r#"[{"id":"retained","a":[60,0],"b":[60,80]}]"#).unwrap(),
    );
    let mut forced = parse(HISTORICAL).unwrap();
    change(
        &mut forced,
        "partition_strategy",
        Json::String("triangulate".into()),
    );
    let mut blind = parse(HISTORICAL).unwrap();
    let mut cuts = array(&blind, "cuts").to_vec();
    change(&mut cuts[1], "z_interval_mm", parse("[5,20]").unwrap());
    change(&mut blind, "cuts", Json::Array(cuts));
    for (i, r) in [guide, forced, blind].into_iter().enumerate() {
        let m = build(&r).unwrap();
        let report = audit(&m).unwrap();
        assert!(!matches!(
            method(&m),
            "facing_edge_ring" | "adjusted_corner_ring"
        ));
        if i == 0 {
            assert!(array(m.field("partition_plan").unwrap(), "edges")
                .iter()
                .flat_map(|edge| array(edge, "sources"))
                .any(|s| text(s, "id") == "guide/retained"));
        }
        let twice = 2 * 174990 + if i == 2 { 5 * area2(&CUTS[1]) } else { 0 };
        let ratio = array(&report, "volume_exact_mm3");
        assert_eq!(
            2 * ratio[0].number::<i64>().unwrap(),
            twice * ratio[1].number::<i64>().unwrap()
        );
    }
    let mut touching = CUTS;
    touching[1][1] = touching[0][0];
    let request = typed(&PLATE, [&touching[0], &touching[1]], 20);
    assert_eq!(build(&request), Err("sketch_contours_touch_or_intersect"));
}

fn rotate_and_double(r: &mut Json) {
    let pair = |p: &Json| {
        let xy = p.items().unwrap();
        [0, 1].map(|i| xy[i].number::<i64>().unwrap())
    };
    let rotate = |ring: &mut Json| {
        let points = array(ring, "vertices")
            .iter()
            .map(|p| {
                let [x, y] = pair(p);
                parse(&format!("[{},{}]", 177 - 2 * y, 2 * x - 145)).unwrap()
            })
            .collect();
        change(ring, "vertices", Json::Array(points));
    };
    let mut outer = r.field("outer").unwrap().clone();
    rotate(&mut outer);
    change(r, "outer", outer);
    let mut holes = array(r, "cuts").to_vec();
    for cut in &mut holes {
        rotate(cut);
        let z = pair(cut.field("z_interval_mm").unwrap()).map(|x| 2 * x);
        change(cut, "z_interval_mm", parse(&format!("{z:?}")).unwrap());
    }
    change(r, "cuts", Json::Array(holes));
    let height = 2 * r.field("height_mm").unwrap().number::<i64>().unwrap();
    change(r, "height_mm", parse(&height.to_string()).unwrap());
    let [x, y] = pair(r.field("top_shift_mm").unwrap());
    change(
        r,
        "top_shift_mm",
        parse(&format!("[{},{}]", -2 * y, 2 * x)).unwrap(),
    );
}

#[test]
fn preserve_the_three_hole_footprint_with_its_top_shift() {
    let cases = parse(include_str!(
        "../docs/results/sketch-planner-polygon-evaluation/cases.json"
    ))
    .unwrap();
    let mut r = array(&cases, "cases")
        .iter()
        .find(|c| text(c, "id") == "seeded_convex_20")
        .unwrap()
        .field("recipe")
        .unwrap()
        .clone();
    for scale in [1, 2] {
        if scale == 2 {
            rotate_and_double(&mut r);
        }
        let model = build(&r).unwrap();
        if scale == 1 {
            assert_eq!(method(&model), "adjusted_corner_ring");
        }
        let report = audit(&model).unwrap();
        assert_eq!(array(&model, "blocks").len(), 27);
        assert_eq!(
            report
                .field("shared_faces")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            34
        );
        assert_eq!(
            report.field("volume_exact_mm3").unwrap().to_string(),
            format!("[{},1]", 22897512 * scale * scale * scale)
        );
    }
}

#[test]
fn no_forced_bridge_when_the_outer_ring_would_fold() {
    let a = [[25, 60], [15, 45], [25, 20], [45, 40]];
    let b = [[75, 40], [95, 20], [105, 45], [95, 60]];
    let m = build(&typed(&PLATE, [&a, &b], 20)).unwrap();
    assert_ne!(method(&m), "facing_edge_ring");
    let r = audit(&m).unwrap();
    let volume = (area2(&PLATE) - area2(&a) - area2(&b)) * 10;
    assert_eq!(
        r.field("volume_exact_mm3").unwrap().to_string(),
        format!("[{volume},1]")
    );
}

#[test]
fn exterior_corner_capacity_survives_preparation_and_native_replay() {
    use solidcraft_trivariate::{
        edge_ops::{
            EdgeOperation, EdgeTreatmentRequest, EdgeTreatmentSelection, RationalMeasure,
            RegularityMode, SelectionTarget,
        },
        embedded_edge_census::census,
        embedded_edge_edit::{audit_operand, prepare_operand, AuthenticatedEdgeSession},
        embedded_edge_prepare::PreparationPolicy,
        nurbs_body::NurbsBody,
    };
    let source = build(&typed(&PLATE, [&CUTS[0], &CUTS[1]], 20)).unwrap();
    let sharp = census(&source).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let session = AuthenticatedEdgeSession::authenticate(prepared.clone()).unwrap();
    let mut corners = BTreeSet::new();
    for chain in array(&sharp, "chains") {
        let pair = array(chain, "design_faces");
        let labels = [0, 1].map(|i| pair[i].text().unwrap().to_owned());
        if !labels
            .iter()
            .all(|l| parse(l).unwrap().items().unwrap()[1].text() == Ok("lateral"))
        {
            continue;
        }
        assert!(corners.insert(labels.clone()));
        for numerator in [1, 3] {
            let size = RationalMeasure {
                numerator,
                denominator: 1,
            };
            for operation in [
                EdgeOperation::Fillet { radius_mm: size },
                EdgeOperation::Chamfer {
                    setback_first_mm: size,
                    setback_second_mm: size,
                },
            ] {
                let request = EdgeTreatmentRequest {
                    operand: prepared.clone(),
                    selection: EdgeTreatmentSelection {
                        target: SelectionTarget::Edge {
                            adjacent_design_faces: labels.clone(),
                            piece_index: chain.field("piece_index").unwrap().number().unwrap(),
                        },
                        include_tangent_chain: Some(false),
                    },
                    operation,
                    regularity: RegularityMode::Geometric,
                    approximation_override_mm: None,
                };
                let (m, _) = session.clone().construct(&request).unwrap();
                assert_eq!(
                    audit_operand(&m).unwrap(),
                    NurbsBody::from_json(m.field("body").unwrap()).unwrap()
                );
            }
        }
    }
    assert_eq!(corners.len(), 4);
}

#[test]
fn a_cheaper_bridge_cannot_buy_a_poor_span() {
    // Same valid footprint as the plate, but its height makes the outer
    // ring too anisotropic. Geometry alone must not force a bridge.
    let thin = build(&typed(&PLATE, [&CUTS[0], &CUTS[1]], 1)).unwrap();
    assert_ne!(method(&thin), "facing_edge_ring");
    audit(&thin).unwrap();

    // This two-cut example would trade a parent for an almost flat cell
    // (planar kappa > 146 at a single corner). Keep the certified layout.
    let mut recipe = parse(include_str!(
        "../docs/site/data/bench-poly-seeded_convex_10/bench_poly_seeded_convex_10.recipe.json"
    ))
    .unwrap();
    for scale in [1, 2] {
        if scale == 2 {
            rotate_and_double(&mut recipe);
        }
        let model = build(&recipe).unwrap();
        assert_ne!(method(&model), "facing_edge_ring");
        let report = audit(&model).unwrap();
        assert_eq!(
            report.field("volume_exact_mm3").unwrap().to_string(),
            format!("[{},1]", 1_272_667_464_i64 * scale * scale * scale)
        );
    }
}
