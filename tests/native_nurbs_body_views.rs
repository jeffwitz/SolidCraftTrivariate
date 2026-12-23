use num_rational::BigRational as Q;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    incidence::Orientation,
    json::{object, Json},
    nurbs_body::{codec::parent_json, DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

const IDENTITY: Orientation = Orientation {
    swap: false,
    flip_first: false,
    flip_second: false,
};

fn r(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}
fn q(v: Ratio) -> Q {
    Q::new(v.numerator().into(), v.denominator().into())
}
fn rq(v: Q) -> Ratio {
    r(v.numer().to_i128().unwrap(), v.denom().to_i128().unwrap())
}
fn rational(value: &Json) -> Ratio {
    let values = value.items().unwrap();
    r(values[0].number().unwrap(), values[1].number().unwrap())
}
fn tangents(normal: usize) -> [usize; 2] {
    let axes: Vec<_> = (0..3).filter(|a| *a != normal).collect();
    [axes[0], axes[1]]
}

fn determinant(vectors: [[i64; 3]; 3]) -> i64 {
    let [a, b, c] = vectors;
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// Independent affine control net; normal reversal keeps a positive map for
/// all eight face orientations and all three parent normal-axis choices.
fn box_parent(
    id: &str,
    minimum: [i64; 3],
    lengths: [i64; 3],
    normal: usize,
    orientation: Orientation,
) -> (NurbsVolume, bool) {
    let axes = tangents(normal);
    let point = |at: [i64; 3], reverse_normal: bool| {
        let tangent = |canonical: usize| {
            let local = if orientation.swap {
                1 - canonical
            } else {
                canonical
            };
            let value = at[axes[local]];
            let flip = if canonical == 0 {
                orientation.flip_first
            } else {
                orientation.flip_second
            };
            if flip {
                1 - value
            } else {
                value
            }
        };
        let n = if reverse_normal {
            1 - at[normal]
        } else {
            at[normal]
        };
        let normalized = [n, tangent(0), tangent(1)];
        std::array::from_fn::<_, 3, _>(|a| minimum[a] + lengths[a] * normalized[a])
    };
    let origin = point([0; 3], false);
    let basis = std::array::from_fn(|a| {
        let mut at = [0; 3];
        at[a] = 1;
        let p = point(at, false);
        std::array::from_fn(|c| p[c] - origin[c])
    });
    let reversed = determinant(basis) < 0;
    let mut controls = Vec::new();
    for i in 0..=1 {
        for j in 0..=1 {
            for k in 0..=1 {
                let p = point([i, j, k], reversed);
                controls.push([p[0], p[1], p[2], 1]);
            }
        }
    }
    let mut parent = NurbsVolume::from_bezier(&BracketBlock {
        id: id.into(),
        degrees: [1; 3],
        controls,
    })
    .unwrap();
    let domains = [
        [r(-3, 1), r(7, 1)],
        [r(2, 1), r(11, 1)],
        [r(-5, 1), r(-1, 1)],
    ];
    parent.knots = domains.map(|[a, b]| vec![a, a, b, b]);
    (parent, reversed)
}

fn insert(parent: &NurbsVolume, axis: usize, fraction: Ratio) -> NurbsVolume {
    let [a, b] = parent.domain().unwrap()[axis];
    parent
        .insert_knot(axis, rq(q(a) + (q(b) - q(a)) * q(fraction)), 1)
        .unwrap()
}

fn face(region: BoundaryRegion) -> DesignBoundaryRegion {
    let feature = format!("{}/{}{}", region.parent_id, region.axis, region.upper);
    DesignBoundaryRegion {
        region,
        feature: feature.clone(),
        lineage: object([("entity_id", Json::String(feature))]),
        metadata: object([]),
    }
}

fn body(parents: Vec<NurbsVolume>, interfaces: Vec<VolumeInterface>) -> NurbsBody {
    let mut boundary_regions = Vec::new();
    for parent in &parents {
        for axis in 0..3 {
            for upper in [false, true] {
                let side = BoundaryRegion::whole(parent, axis, upper).unwrap();
                if !interfaces
                    .iter()
                    .flat_map(|i| [&i.first, &i.second])
                    .any(|r| r == &side)
                {
                    boundary_regions.push(face(side));
                }
            }
        }
    }
    NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn pair(orientation: Orientation, normal: usize) -> NurbsBody {
    let (a, _) = box_parent("left parent", [0, 0, 0], [1, 2, 3], 0, IDENTITY);
    let (b, reversed) = box_parent("right parent", [1, 0, 0], [2, 2, 3], normal, orientation);
    let interface = VolumeInterface {
        first: BoundaryRegion::whole(&a, 0, true).unwrap(),
        second: BoundaryRegion::whole(&b, normal, reversed).unwrap(),
        orientation,
    };
    body(vec![a, b], vec![interface])
}

fn assert_step(body: &NurbsBody) {
    let text = body.export_step().expect("closed STEP export");
    assert!(text.starts_with("ISO-10303-21;"));
    assert_eq!(text.matches("MANIFOLD_SOLID_BREP").count(), 1);
    assert_eq!(text.matches("CLOSED_SHELL").count(), 1);
    assert!(text.contains("RATIONAL_B_SPLINE_SURFACE"));
}

fn cell_count(view: &Json, parent: &str) -> usize {
    view.field("parent_cells")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .filter(|cell| cell.field("parent").unwrap().text().unwrap() == parent)
        .count()
}

#[test]
fn independent_knot_partitions_export_without_rewriting_neighbors() {
    let mut native = pair(IDENTITY, 0);
    let untouched = parent_json(&native.parents[1]).to_string();
    native.parents[0] = insert(&native.parents[0].elevate_degree(1, 3).unwrap(), 1, r(1, 3));
    assert_eq!(parent_json(&native.parents[1]).to_string(), untouched);
    let saved = native.to_json().to_string();
    let view = native.conforming_view().unwrap();
    assert_eq!(native.to_json().to_string(), saved);
    assert_eq!(parent_json(&native.parents[1]).to_string(), untouched);
    assert_eq!(native.parents.len(), 2);
    assert_eq!(cell_count(&view, "left parent"), 2);
    assert_eq!(cell_count(&view, "right parent"), 2);
    assert_eq!(native.conforming_view().unwrap(), view);
    let restored = NurbsBody::from_json(&native.to_json()).unwrap();
    assert_eq!(restored.conforming_view().unwrap(), view);
    assert_step(&native);
    assert_eq!(native.to_json().to_string(), saved);
}

#[test]
fn partial_interface_restrictions_cut_only_the_temporary_view() {
    let (a, _) = box_parent("large", [0, 0, 0], [1, 4, 3], 0, IDENTITY);
    let (b, _) = box_parent("small", [1, 0, 0], [1, 2, 3], 0, IDENTITY);
    let mut region = BoundaryRegion::whole(&a, 0, true).unwrap();
    let entire = region.domain;
    let mid = rq((q(entire[0][0]) + q(entire[0][1])) / Q::from_integer(2.into()));
    region.domain[0][1] = mid;
    let interface = VolumeInterface {
        first: region.clone(),
        second: BoundaryRegion::whole(&b, 0, false).unwrap(),
        orientation: IDENTITY,
    };
    let mut native = body(vec![a, b], vec![interface]);
    let remaining = native
        .boundary_regions
        .iter_mut()
        .find(|f| f.region.parent_id == "large" && f.region.axis == 0 && f.region.upper)
        .unwrap();
    remaining.region.domain[0][0] = mid;
    native.parents[1] = insert(&native.parents[1], 1, r(2, 3));
    native.parents[0] = insert(&native.parents[0], 2, r(1, 3));
    let saved = native.to_json().to_string();
    let view = native.conforming_view().unwrap();
    assert_eq!(cell_count(&view, "large"), 6);
    assert_eq!(cell_count(&view, "small"), 4);
    assert_step(&native);
    assert_eq!(native.to_json().to_string(), saved);
    for row in view.field("design_faces").unwrap().items().unwrap() {
        assert!(row.field("parent_region").is_ok());
        assert!(row.field("lineage").unwrap().field("entity_id").is_ok());
    }
}

#[test]
fn swapped_flipped_faces_and_different_degrees_close_exactly() {
    for mask in 0..8 {
        let orientation = Orientation {
            swap: mask & 1 != 0,
            flip_first: mask & 2 != 0,
            flip_second: mask & 4 != 0,
        };
        let normal = mask % 3;
        let mut native = pair(orientation, normal);
        native.parents[0] = insert(&native.parents[0].elevate_degree(1, 3).unwrap(), 1, r(2, 5));
        native.parents[1] = insert(
            &native.parents[1]
                .elevate_degree(tangents(normal)[1], 2)
                .unwrap(),
            tangents(normal)[0],
            r(1, 4),
        );
        let before = native.to_json().to_string();
        let view = native
            .conforming_view()
            .unwrap_or_else(|e| panic!("orientation {mask}: {e}"));
        assert!(
            view.field("topology")
                .unwrap()
                .field("interfaces")
                .unwrap()
                .items()
                .unwrap()
                .len()
                >= 3
        );
        assert_step(&native);
        assert_eq!(before, native.to_json().to_string());
    }
}

fn source_domain() -> Json {
    let endpoint = |n: i32| {
        object([
            ("numerator", Json::Number(n.to_string())),
            ("denominator", Json::Number("1".into())),
        ])
    };
    object([
        ("entity_id", Json::String("source curve".into())),
        (
            "oriented_subinterval",
            Json::Array(vec![endpoint(7i32), endpoint(3i32)]),
        ),
        ("orientation_reversed", Json::Bool(true)),
    ])
}

fn curved_parent() -> NurbsVolume {
    let mut controls = Vec::new();
    for i in 0..=2 {
        for j in 0..=1 {
            for k in 0..=1 {
                controls.push([i, 2 * j + if i == 2 { 2 } else { 0 }, 2 * k, 2]);
            }
        }
    }
    NurbsVolume::from_bezier(&BracketBlock {
        id: "curved extrusion".into(),
        degrees: [2, 1, 1],
        controls,
    })
    .unwrap()
}

#[test]
fn source_intervals_follow_exact_derived_domains_and_keep_reversal() {
    let parent = insert(&insert(&curved_parent(), 0, r(1, 3)), 2, r(1, 2));
    let mut native = body(vec![parent], vec![]);
    let source = native
        .boundary_regions
        .iter_mut()
        .find(|f| f.region.axis == 1 && !f.region.upper)
        .unwrap();
    source.metadata = object([
        ("source_domain", source_domain()),
        ("custom_tag", Json::String("keep me".into())),
    ]);
    let saved = native.to_json().to_string();
    let view = native.conforming_view().unwrap();
    let mut count = 0;
    for face in view.field("design_faces").unwrap().items().unwrap() {
        let Ok(source) = face.field("source_domain") else {
            continue;
        };
        count += 1;
        let domain = face
            .field("parent_region")
            .unwrap()
            .field("domain")
            .unwrap()
            .items()
            .unwrap();
        let interval = domain[0].items().unwrap();
        let actual = source
            .field("oriented_subinterval")
            .unwrap()
            .items()
            .unwrap();
        for end in 0..2 {
            let expected =
                Q::from_integer(7.into()) - Q::from_integer(4.into()) * q(rational(&interval[end]));
            let value = &actual[end];
            let stored = r(
                value.field("numerator").unwrap().number().unwrap(),
                value.field("denominator").unwrap().number().unwrap(),
            );
            assert_eq!(q(stored), expected);
        }
        assert!(source
            .field("orientation_reversed")
            .unwrap()
            .bool()
            .unwrap());
        assert_eq!(face.field("custom_tag").unwrap().text().unwrap(), "keep me");
    }
    assert_eq!(count, 4);
    assert_step(&native);
    assert_eq!(native.to_json().to_string(), saved);
}

#[test]
fn ambiguous_source_axis_refuses_until_explicitly_supplied() {
    let mut native = pair(IDENTITY, 0);
    native.parents[0] = insert(&native.parents[0], 1, r(1, 3));
    let index = native
        .boundary_regions
        .iter()
        .position(|f| f.region.parent_id == "left parent" && f.region.axis == 0 && !f.region.upper)
        .unwrap();
    native.boundary_regions[index].metadata = object([("source_domain", source_domain())]);
    let saved = native.to_json().to_string();
    assert!(native
        .conforming_view()
        .unwrap_err()
        .contains("ambiguous source-domain"));
    assert_eq!(native.to_json().to_string(), saved);
    let Json::Object(fields) = &mut native.boundary_regions[index].metadata else {
        unreachable!()
    };
    fields.insert("source_parameter_axis".into(), Json::Number("1".into()));
    let saved = native.to_json().to_string();
    assert_step(&native);
    assert_eq!(native.to_json().to_string(), saved);
}

#[test]
fn invalid_topology_budget_and_disconnected_shells_refuse_atomically() {
    let mut native = pair(IDENTITY, 0);
    native.parents[0] = insert(&native.parents[0], 1, r(1, 3));
    let saved = native.to_json().to_string();
    assert!(native
        .conforming_view_with_budget(3)
        .unwrap_err()
        .contains("budget"));
    assert_eq!(native.to_json().to_string(), saved);
    native.interfaces[0].orientation.flip_first = true;
    let saved = native.to_json().to_string();
    assert!(native
        .conforming_view()
        .unwrap_err()
        .contains("interface mismatch"));
    assert_eq!(native.to_json().to_string(), saved);
    let (a, _) = box_parent("isolated first", [0, 0, 0], [1, 1, 1], 0, IDENTITY);
    let (b, _) = box_parent("isolated second", [3, 0, 0], [1, 1, 1], 0, IDENTITY);
    let disconnected = body(vec![a, b], vec![]);
    let saved = disconnected.to_json().to_string();
    assert!(disconnected
        .conforming_view()
        .unwrap_err()
        .contains("unexpected_boundary_shell_count"));
    assert_eq!(disconnected.to_json().to_string(), saved);
}

#[test]
fn temporary_restrictions_do_not_require_one_global_i64_control_gauge() {
    let (parent, _) = box_parent("independent gauges", [0, 0, 0], [1, 1, 1], 0, IDENTITY);
    let fractions = [
        r(1_000_000, 3_000_001),
        r(1_500_000, 3_000_002),
        r(2_000_000, 3_000_003),
    ];
    let interval = parent.domain().unwrap()[1];
    let parameter =
        |fraction: Ratio| rq(q(interval[0]) + (q(interval[1]) - q(interval[0])) * q(fraction));
    let first = parent.insert_knot(1, parameter(fractions[0]), 1).unwrap();
    let second = first.insert_knot(1, parameter(fractions[1]), 1).unwrap();
    assert_eq!(
        second
            .insert_knot(1, parameter(fractions[2]), 1)
            .unwrap_err(),
        solidcraft_trivariate::nurbs_volume::NurbsVolumeError::CoefficientOverflow
    );
    let mut native = body(vec![parent], vec![]);
    let index = native
        .boundary_regions
        .iter()
        .position(|f| f.region.axis == 0 && !f.region.upper)
        .unwrap();
    let semantic = native.boundary_regions.remove(index);
    let cuts = [
        interval[0],
        parameter(fractions[0]),
        parameter(fractions[1]),
        parameter(fractions[2]),
        interval[1],
    ];
    for endpoints in cuts.windows(2) {
        let mut face = semantic.clone();
        face.region.domain[0] = [endpoints[0], endpoints[1]];
        native.boundary_regions.push(face);
    }
    let before = native.to_json().to_string();
    let view = native
        .conforming_view()
        .expect("each final cell has its own representable positive gauge");
    assert_eq!(cell_count(&view, "independent gauges"), 4);
    assert_eq!(planar_shell_volume(&view), q(r(1, 1)));
    assert_step(&native);
    assert_eq!(native.to_json().to_string(), before);
}

#[test]
fn a_genuine_final_cell_coefficient_overflow_still_refuses_atomically() {
    let (parent, _) = box_parent("final gauge limit", [0, 0, 0], [1, 1, 1], 0, IDENTITY);
    let interval = parent.domain().unwrap()[1];
    let parameter =
        |fraction: Ratio| rq(q(interval[0]) + (q(interval[1]) - q(interval[0])) * q(fraction));
    let cuts = [
        interval[0],
        parameter(r(1_000_000_000, 5_000_000_001)),
        parameter(r(4_000_000_001, 5_000_000_002)),
        interval[1],
    ];
    let mut native = body(vec![parent], vec![]);
    let index = native
        .boundary_regions
        .iter()
        .position(|f| f.region.axis == 0 && !f.region.upper)
        .unwrap();
    let semantic = native.boundary_regions.remove(index);
    for endpoints in cuts.windows(2) {
        let mut face = semantic.clone();
        face.region.domain[0] = [endpoints[0], endpoints[1]];
        native.boundary_regions.push(face);
    }
    let before = native.to_json().to_string();
    let error = native.conforming_view().unwrap_err();
    assert!(
        error.contains("temporary cell coefficient encoding"),
        "{error}"
    );
    assert!(error.contains("exceeds i64"), "{error}");
    assert!(native.export_step().unwrap_err().contains("exceeds i64"));
    assert_eq!(native.to_json().to_string(), before);
}

fn next(state: &mut u64) -> u64 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    *state
}

fn transform(native: &mut NurbsBody, seed: usize, state: &mut u64) -> i128 {
    let scale = 1 + (next(state) % 5) as i64;
    let translation: [i64; 3] = std::array::from_fn(|_| (next(state) % 101) as i64 - 50);
    let permutation = match seed % 3 {
        0 => [0, 1, 2],
        1 => [1, 2, 0],
        _ => [2, 0, 1],
    };
    let signs = if seed % 2 == 0 {
        [1, 1, 1]
    } else {
        [-1, -1, 1]
    };
    for parent in &mut native.parents {
        for point in &mut parent.controls {
            let old = *point;
            for c in 0..3 {
                point[c] = scale * signs[c] * old[permutation[c]] + translation[c] * old[3];
            }
        }
    }
    i128::from(scale)
}

/// Independent exact divergence formula on the planar exterior quadrilaterals
/// of the seeded affine boxes; no production volume or quadrature routine.
fn planar_shell_volume(view: &Json) -> Q {
    let blocks = view.field("blocks").unwrap().items().unwrap();
    let mut total = Q::from_integer(0.into());
    for face in view.field("design_faces").unwrap().items().unwrap() {
        let id = face.field("block").unwrap().text().unwrap();
        let block = blocks
            .iter()
            .find(|block| block.field("id").unwrap().text().unwrap() == id)
            .unwrap();
        let p: Vec<usize> = block
            .field("degrees")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|n| n.number().unwrap())
            .collect();
        let side = face.field("side").unwrap().text().unwrap().as_bytes();
        let normal = match side[0] {
            b'u' => 0,
            b'v' => 1,
            _ => 2,
        };
        let upper = side[1] == b'1';
        let axes = tangents(normal);
        let mut points = Vec::new();
        for at in [
            [0, 0],
            [p[axes[0]], 0],
            [p[axes[0]], p[axes[1]]],
            [0, p[axes[1]]],
        ] {
            let mut xyz = [0; 3];
            xyz[normal] = usize::from(upper) * p[normal];
            xyz[axes[0]] = at[0];
            xyz[axes[1]] = at[1];
            let index = (xyz[0] * (p[1] + 1) + xyz[1]) * (p[2] + 1) + xyz[2];
            let h = block.field("controls").unwrap().items().unwrap()[index]
                .items()
                .unwrap();
            let weight: i128 = h[3].number().unwrap();
            points.push(std::array::from_fn::<_, 3, _>(|c| {
                q(r(h[c].number().unwrap(), weight))
            }));
        }
        if !(upper ^ (normal == 1)) {
            points.reverse();
        }
        for triangle in [[0, 1, 2], [0, 2, 3]] {
            let a = &points[triangle[0]];
            let b = &points[triangle[1]];
            let c = &points[triangle[2]];
            total += &a[0] * (&b[1] * &c[2] - &b[2] * &c[1])
                - &a[1] * (&b[0] * &c[2] - &b[2] * &c[0])
                + &a[2] * (&b[0] * &c[1] - &b[1] * &c[0]);
        }
    }
    total / Q::from_integer(6.into())
}

#[test]
fn fifty_seeded_bodies_keep_native_parents_and_export_closed_shells() {
    let mut state = 0x7d74_19b3_557a_08cdu64;
    for seed in 0..50 {
        let mask = next(&mut state) % 8;
        let normal = (next(&mut state) % 3) as usize;
        let orientation = Orientation {
            swap: mask & 1 != 0,
            flip_first: mask & 2 != 0,
            flip_second: mask & 4 != 0,
        };
        let mut native = pair(orientation, normal);
        let left_degree = 1 + (next(&mut state) % 3) as usize;
        let right_degree = 1 + (next(&mut state) % 3) as usize;
        native.parents[0] = native.parents[0].elevate_degree(1, left_degree).unwrap();
        native.parents[1] = native.parents[1]
            .elevate_degree(tangents(normal)[1], right_degree)
            .unwrap();
        native.parents[0] = insert(
            &native.parents[0],
            1,
            r(1 + (next(&mut state) % 3) as i128, 5),
        );
        native.parents[1] = insert(
            &native.parents[1],
            tangents(normal)[0],
            r(1 + (next(&mut state) % 4) as i128, 7),
        );
        if seed % 3 == 0 {
            native.parents[0] = insert(&native.parents[0], 0, r(2, 5));
        }
        let expected_scale = transform(&mut native, seed, &mut state);
        let before = native.to_json().to_string();
        let view = native
            .conforming_view()
            .unwrap_or_else(|e| panic!("seed {seed}: {e}"));
        assert!(cell_count(&view, "left parent") >= 2);
        assert!(cell_count(&view, "right parent") >= 2);
        assert_eq!(
            planar_shell_volume(&view),
            q(r(18 * expected_scale.pow(3), 1)),
            "seed {seed}"
        );
        assert_step(&native);
        assert_eq!(native.to_json().to_string(), before, "seed {seed}");
        println!("native parent view seed {seed}: closed, immutable, STEP exported");
    }
}

#[test]
fn matching_extrusion_caps_resolve_affine_source_traces_on_all_axes() {
    let mut seed = 0x731a_u64;
    for case in 0..50 {
        let axial = case % 3;
        let normal = tangents(axial)[case % 2];
        let curve = tangents(normal).into_iter().find(|&t| t != axial).unwrap();
        let (p, _) = box_parent("stock", [0; 3], [3, 5, 11], axial, IDENTITY);
        let mut native = body(
            vec![insert(&insert(&p, axial, r(1, 2)), curve, r(1, 3))],
            vec![],
        );
        transform(&mut native, case, &mut seed);
        for f in &mut native.boundary_regions {
            if f.region.axis == axial {
                let role = if f.region.upper {
                    "cap_end"
                } else {
                    "cap_start"
                };
                f.lineage = object([
                    ("operation_id", Json::String("extrusion".into())),
                    ("role", Json::String(role.into())),
                ]);
            } else if f.region.axis == normal && !f.region.upper {
                f.lineage = object([
                    ("operation_id", Json::String("extrusion".into())),
                    ("role", Json::String("lateral".into())),
                    ("sketch_entity_id", Json::String("source curve".into())),
                ]);
                f.metadata = object([("source_domain", source_domain())]);
            }
        }
        let original = native.to_json();
        let view = native.conforming_view().unwrap();
        assert_eq!(native.to_json(), original);
        let mut source_intervals = Vec::new();
        for f in view.field("design_faces").unwrap().items().unwrap() {
            if let Ok(s) = f.field("source_domain") {
                let ends = s.field("oriented_subinterval").unwrap().items().unwrap();
                source_intervals.push(
                    ends.iter()
                        .map(|end| {
                            q(r(
                                end.field("numerator").unwrap().number().unwrap(),
                                end.field("denominator").unwrap().number().unwrap(),
                            ))
                        })
                        .collect::<Vec<_>>(),
                );
            }
        }
        source_intervals.sort();
        assert_eq!(
            source_intervals,
            [
                vec![q(r(17, 3)), q(r(3, 1))],
                vec![q(r(17, 3)), q(r(3, 1))],
                vec![q(r(7, 1)), q(r(17, 3))],
                vec![q(r(7, 1)), q(r(17, 3))]
            ]
        );
        let cap = native
            .boundary_regions
            .iter_mut()
            .find(|f| f.region.axis == axial && f.region.upper)
            .unwrap();
        cap.lineage = object([
            ("operation_id", Json::String("other extrusion".into())),
            ("role", Json::String("cap_end".into())),
        ]);
        assert!(native
            .conforming_view()
            .unwrap_err()
            .contains("ambiguous source-domain"));
    }
}

#[test]
fn persisted_pockets_have_exact_conforming_views_without_rewriting_native_bodies() {
    for (source, parents, cells) in [
        (
            include_str!("regressions/pocket_source_domain/regular.json"),
            9,
            34,
        ),
        (
            include_str!("regressions/pocket_source_domain/compact.json"),
            5,
            9,
        ),
    ] {
        let doc = solidcraft_trivariate::json::parse(source).unwrap();
        let body = NurbsBody::from_json(doc.field("body").unwrap()).unwrap();
        let before = body.to_json();
        assert_eq!(body.parents.len(), parents);
        let view = body.conforming_view().unwrap();
        assert_eq!(view.field("blocks").unwrap().items().unwrap().len(), cells);
        assert_eq!(body.to_json(), before);
    }
}

#[test]
fn t_junction_preserves_small_intervals_and_reports_propagation_budget() {
    let native = partial_strip(1, 1);
    let before = native.to_json();
    let error = native.conforming_view_with_budget(7).unwrap_err();
    assert!(error.contains("at least 8 cells"), "{error}");
    let shape = native.conforming_partition_shape(8).unwrap();
    assert_eq!(shape["stock"], [1, 2, 2]);
    assert_eq!(shape["sliver"], [1, 1, 2]);
    let view = native.conforming_view_with_budget(8).unwrap();
    assert_eq!(cell_count(&view, "stock"), 4);
    assert_eq!(cell_count(&view, "sliver"), 2);
    assert_eq!(cell_count(&view, "rest"), 2);
    assert_eq!(before, native.to_json());
}

fn partial_strip(width: i64, cuts: i64) -> NurbsBody {
    let (a, _) = box_parent("stock", [0, 0, 0], [1, 10000, 1], 0, IDENTITY);
    let (b, _) = box_parent("sliver", [1, 0, 0], [1, width, 1], 0, IDENTITY);
    let (c, _) = box_parent("rest", [1, width, 0], [1, 10000 - width, 1], 0, IDENTITY);
    let mut lower = BoundaryRegion::whole(&a, 0, true).unwrap();
    let mut upper = lower.clone();
    let [lo, hi] = lower.domain[0].map(q);
    let split = rq(&lo + (hi - &lo) * q(r(width.into(), 10000)));
    lower.domain[0][1] = split;
    upper.domain[0][0] = split;
    let link = |first, second| VolumeInterface {
        first,
        second,
        orientation: IDENTITY,
    };
    let links = vec![
        link(lower, BoundaryRegion::whole(&b, 0, false).unwrap()),
        link(upper, BoundaryRegion::whole(&c, 0, false).unwrap()),
        link(
            BoundaryRegion::whole(&b, 1, true).unwrap(),
            BoundaryRegion::whole(&c, 1, false).unwrap(),
        ),
    ];
    let b = (1..=cuts).fold(b, |b, i| insert(&b, 2, r(i.into(), (cuts + 2).into())));
    let mut native = body(vec![a, b, c], links);
    native
        .boundary_regions
        .retain(|f| !(f.region.parent_id == "stock" && f.region.axis == 0 && f.region.upper));
    native
}

#[test]
fn t_junction_counts_separate_offset_from_number_of_transverse_knots() {
    for (width, cuts) in [
        (1000, 1),
        (100, 1),
        (10, 1),
        (1, 1),
        (1, 0),
        (1, 2),
        (1, 4),
        (1, 8),
    ] {
        let native = partial_strip(width, cuts);
        let before = native.to_json();
        native.validate_structure().unwrap();
        native.validate_interface_orientation().unwrap();
        let layers = cuts as usize + 1;
        let budget = 4 * layers;
        let shape = native.conforming_partition_shape(budget).unwrap();
        assert_eq!(shape["stock"], [1, 2, layers]);
        for id in ["sliver", "rest"] {
            assert_eq!(shape[id], [1, 1, layers]);
        }
        let view = native.conforming_view_with_budget(budget).unwrap();
        for (id, expected) in [("stock", 2 * layers), ("sliver", layers), ("rest", layers)] {
            assert_eq!(cell_count(&view, id), expected);
        }
        assert!(native.conforming_partition_shape(budget - 1).is_err());
        assert_eq!(native.to_json(), before);
        println!(
            "width={width}/10000 knots={cuts} native_cells={} derived_cells={budget}",
            layers + 2
        );
    }
}

#[test]
fn shared_extraction_is_local_to_one_validation() {
    let mut state = 0x7358c129_u64;
    for i in 0..50 {
        let cuts = (next(&mut state) % 8) as i64;
        let mut b = partial_strip(1 + (next(&mut state) % 9999) as i64, cuts);
        for pose in 0..2 {
            if pose != 0 {
                transform(&mut b, i, &mut state);
            }
            // Two interfaces use the sliced parent and the other one
            // compares exactly one cell, independently of the split width.
            let expected = 2 * (cuts + 1) as usize + 1;
            let saved = b.to_json();
            assert_eq!(
                b.validate_structure().unwrap().compared_interface_cells,
                expected
            );
            b.interfaces.reverse();
            assert_eq!(
                b.validate_structure().unwrap().compared_interface_cells,
                expected
            );
            // Same allocation, same names and same number of knots: any
            // surviving cache would now incorrectly accept a broken join.
            b.parents[1].controls[0][0] += 1;
            let broken = b.to_json();
            assert_eq!(
                b.validate_structure().unwrap_err(),
                "NURBS interface mismatch"
            );
            assert_eq!(broken, b.to_json());
            b.parents[1].controls[0][0] -= 1;
            b.interfaces.reverse();
            assert_eq!(saved, b.to_json());
            assert_eq!(
                b.validate_structure().unwrap().compared_interface_cells,
                expected
            );
        }
    }
}

// A boundary-only seam forces a large, odd homogeneous denominator in
// both descendants. Exact geometry has four planar sides and two caps.
fn remote_box(start: [i64; 3], width: i64, axis: usize, denominator: i128) -> NurbsBody {
    let (parent, _) = box_parent("translated", start, [width; 3], axis, IDENTITY);
    let mut native = body(vec![parent], vec![]);
    let index = native
        .boundary_regions
        .iter()
        .position(|f| f.region.axis == axis && !f.region.upper)
        .unwrap();
    let mut second = native.boundary_regions[index].clone();
    let [a, b] = second.region.domain[0];
    let seam = rq(q(a) + (q(b) - q(a)) * q(r(denominator / 2, denominator)));
    second.region.domain[0][0] = seam;
    native.boundary_regions[index].region.domain[0][1] = seam;
    native.boundary_regions.push(second);
    native
}

#[test]
fn exact_common_step_origin_is_not_a_persistent_body_translation() {
    let mut state = 0xfe48108f;
    for _ in 0..50 {
        let t: [i64; 3] = std::array::from_fn(|i| {
            (20_000 + (next(&mut state) % 10_000) as i64) * if i % 2 == 0 { 1 } else { -1 }
        });
        let axis = next(&mut state) as usize % 3;
        let d = 1_000_000_000_000_001 + 2 * i128::from(next(&mut state) % 100_000);
        for (start, width, normal) in [
            (t, 1, axis),
            (
                [-2 * t[1] + 13, 2 * t[2] - 27, -2 * t[0] + 71],
                2,
                (axis + 2) % 3,
            ),
        ] {
            let native = remote_box(start, width, normal, d);
            let before = native.to_json();
            // Legacy world-grid representation is *still* unrepresentable.
            assert!(native
                .conforming_view()
                .unwrap_err()
                .contains("exceeds i64"));
            let step = native.export_step().unwrap();
            assert_eq!(native.to_json(), before);
            assert_eq!(step.matches("CLOSED_SHELL").count(), 1);
            assert_eq!(step.matches("ADVANCED_FACE(").count(), 10);
            // STEP also emits the representation origin, not a pole.
            let placement = step
                .lines()
                .find_map(|s| {
                    s.split_once("AXIS2_PLACEMENT_3D('',")
                        .map(|(_, x)| x.split(',').next().unwrap())
                })
                .unwrap();
            let mut frames = 0;
            let mut corners = std::collections::BTreeSet::new();
            for (id, pole) in step
                .lines()
                .filter_map(|s| s.split_once(" = CARTESIAN_POINT('',("))
            {
                let xyz: Vec<_> = pole
                    .split_once(')')
                    .unwrap()
                    .0
                    .split(',')
                    .map(|x| x.parse::<f64>().unwrap())
                    .collect();
                assert_eq!(xyz.len(), 3);
                if id == placement {
                    assert_eq!(xyz, [0.; 3]);
                    frames += 1;
                    continue;
                }
                // The old shell has an independent gauge per edge, corner
                // and face; a corner may keep the full cell denominator or
                // be reduced to weight 1. Check both gauges without epsilon.
                let mut site = [0; 3];
                for i in 0..3 {
                    let x = i128::from(start[i]);
                    let y = x + i128::from(width);
                    let meet = x * d + i128::from(width) * (d / 2);
                    let unit = |v: i128| v as f64 / d as f64;
                    site[i] = if xyz[i] == x as f64 || xyz[i] == unit(x * d) {
                        0
                    } else if xyz[i] == y as f64 || xyz[i] == unit(y * d) {
                        2
                    } else {
                        assert_eq!(xyz[i], unit(meet));
                        1
                    };
                }
                corners.insert(site);
            }
            assert_eq!(frames, 1);
            assert_eq!(corners.len(), 12);
        }
    }
}
