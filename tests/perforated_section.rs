use solidcraft_trivariate::exact::bezier::Q;
use solidcraft_trivariate::json::parse;
use solidcraft_trivariate::section_patches::{
    closed_profile_from_spans, NativeFeature, PocketFrame, TransverseProfileRequest,
};

fn model(scale: i64, turn: bool, offset: i64) -> (NativeFeature, TransverseProfileRequest) {
    varied(scale, turn, offset, 0)
}

fn edge_name(variant: i64, side: i64) -> String {
    if variant == 0 {
        format!("l{side}")
    } else {
        format!("segment-{variant}-{side}")
    }
}

fn varied(
    scale: i64,
    turn: bool,
    offset: i64,
    variant: i64,
) -> (NativeFeature, TransverseProfileRequest) {
    let recipe = parse(include_str!("regressions/perforated_section.json")).unwrap();
    let feature = transformed(recipe, 30 + variant % 5, variant, scale, turn, offset);
    let mut spans: Vec<Vec<[f64; 3]>> = vec![
        vec![
            [-7.5, 17.5, 1.0],
            [-6.234326394693071, 23.889419247259507, 1.0],
            [14.27198869000037, 23.393912228702114, 1.0],
            [16.0, 18.5, 1.0],
        ],
        vec![
            [16.0, 18.5, 1.0],
            [17.46241457568407, 14.358286034381337, 1.0],
            [5.475388806637142, 7.066336073245559, 1.0],
            [-2.0, 10.0, 1.0],
        ],
        vec![
            [-2.0, 10.0, 1.0],
            [-5.49266717046692, 11.370672743745578, 1.0],
            [-8.000459647562364, 14.973561516014824, 1.0],
            [-7.5, 17.5, 1.0],
        ],
    ];
    for p in spans.iter_mut().flatten() {
        for x in &mut p[..2] {
            *x = (*x * 1024.).round() / 1024. * scale as f64;
        }
    }
    // Change the handle length at just one end of the first cubic.
    // The span endpoints are unchanged. This is not a rigid transform.
    for axis in 0..2 {
        let start = spans[0][0][axis];
        spans[0][1][axis] = start + (spans[0][1][axis] - start) * (1. + variant as f64 / 512.);
    }
    let body = feature.body();
    let face = body
        .split_edge_face_regions()
        .unwrap()
        .iter()
        .position(|&i| {
            let r = &body.boundary_regions[i];
            r.lineage.field("role").and_then(|v| v.text()) == Ok("lateral")
                && r.lineage.field("sketch_entity_id").and_then(|v| v.text())
                    == Ok(edge_name(variant, 1).as_str())
        })
        .unwrap();
    let vector = |a: [i64; 3]| a.map(|n| Q::from_integer(n.into()));
    let request = TransverseProfileRequest {
        contour: "lateral-removal".into(),
        profile: closed_profile_from_spans(
            &spans,
            &["a", "b", "c"].map(str::to_owned),
            "lateral-removal",
        )
        .unwrap(),
        sketch_feature: "side-sketch".into(),
        host_entry_face: "attached-to-left-wall".into(),
        entry_face_identity: feature.lateral_entry_for_host_ordinal(face).unwrap(),
        frame: PocketFrame {
            origin: if turn {
                [
                    Q::new((45 * scale).into(), 2.into()),
                    Q::from_integer(offset.into()),
                    Q::from_integer(0.into()),
                ]
            } else {
                [
                    Q::from_integer(offset.into()),
                    Q::new((-45 * scale).into(), 2.into()),
                    Q::from_integer(0.into()),
                ]
            },
            x_axis: vector(if turn { [0, 1, 0] } else { [1, 0, 0] }),
            y_axis: vector([0, 0, 1]),
            normal: vector(if turn { [1, 0, 0] } else { [0, -1, 0] }),
        },
        depth: Q::from_integer((12 * scale).into()),
    };
    (feature, request)
}
#[test]
fn perforated_section_replay() {
    let (mut f, mut req) = model(1, false, 0);
    let original = f.to_json();
    let depth = req.depth.clone();
    req.depth = Q::from_integer(20.into());
    assert_eq!(
        f.set_local_transverse_profile(req.clone()).err(),
        Some("lateral_section_no_certified_separator")
    );
    assert_eq!(f.to_json(), original);
    req.depth = depth;
    f.set_local_transverse_profile(req).unwrap();
    f.body().certified_spans(4096).unwrap();
    assert_eq!(
        NativeFeature::from_json(&f.to_json()).unwrap().body(),
        f.body()
    );
}
#[test]
#[ignore = "T3 generated lateral sections"]
fn seeded_perforated_sections() {
    let mut state = 0x94a2e3u64;
    for i in 0..50 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let (mut f, mut req) = model(1 + (i % 2), i % 4 >= 2, (state % 1000) as i64 - 500);
        req.depth = Q::new(
            ((80 + (state >> 32) % 60) * (1 + i as u64 % 2)).into(),
            10.into(),
        );
        f.set_local_transverse_profile(req).unwrap();
    }
}

#[test]
fn rectangular_cut_keeps_the_original_aperture() {
    let (mut f, mut req) = model(1, true, 2);
    let corners = [[-3., 10., 1.], [5., 10., 1.], [5., 15., 1.], [-3., 15., 1.]];
    let spans: Vec<_> = (0..4)
        .map(|i| vec![corners[i], corners[(i + 1) % 4]])
        .collect();
    req.profile = closed_profile_from_spans(
        &spans,
        &["a", "b", "c", "d"].map(str::to_string),
        &req.contour,
    )
    .unwrap();
    f.set_local_transverse_profile(req).unwrap();
    assert!(f.body().boundary_regions.iter().any(|r| r
        .lineage
        .field("operation_id")
        .and_then(|v| v.text())
        == Ok("sketch1-hole1-op")));
    f.body().certified_spans(4096).unwrap();
}

#[test]
fn cap_after_lateral() {
    use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
    let (mut f, req) = model(1, false, 0);
    f.set_local_transverse_profile(req).unwrap();
    let saved = f.to_json();
    let large = RationalMeasure {
        numerator: 8,
        denominator: 1,
    };
    assert_eq!(
        f.cap_edit(
            "sketch1-outline",
            true,
            EdgeOperation::Fillet { radius_mm: large }
        )
        .err(),
        Some("native_cap_lateral_clearance")
    );
    assert_eq!(saved, f.to_json());
    let r = RationalMeasure {
        numerator: 1,
        denominator: 4,
    };
    f.cap_edit(
        "sketch1-outline",
        true,
        EdgeOperation::Fillet { radius_mm: r },
    )
    .unwrap();
    f.body().certified_spans(4096).unwrap();
    assert_eq!(
        f.body(),
        NativeFeature::from_json(&f.to_json()).unwrap().body()
    );
}

#[test]
#[ignore = "T3 perimeter edits after an attached lateral cut"]
fn seeded_cap_after_lateral() {
    use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
    let mut state = 0x9dab37u64;
    for i in 0..50 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let scale = 1 + i % 2;
        let (mut f, req) = model(scale, i % 4 >= 2, (state % 1000) as i64 - 500);
        f.set_local_transverse_profile(req).unwrap();
        let r = RationalMeasure {
            numerator: i128::from(scale) * (1 + i128::from((state >> 32) % 4)),
            denominator: 8,
        };
        let operation = if i % 8 < 4 {
            EdgeOperation::Fillet { radius_mm: r }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: r,
                setback_second_mm: r,
            }
        };
        f.cap_edit("sketch1-outline", i % 16 < 8, operation)
            .unwrap_or_else(|e| panic!("case {i}: {e}"));
        f.body().certified_spans(4096).unwrap();
    }
}

#[test]
fn separated_beyond_original_control_hull() {
    let input = parse(include_str!("regressions/perforated_clearance.json")).unwrap();
    let mut f =
        NativeFeature::new("clearance".into(), input.field("base").unwrap().clone()).unwrap();
    let face = f
        .body()
        .split_edge_face_regions()
        .unwrap()
        .iter()
        .position(|&i| {
            f.body().boundary_regions[i]
                .lineage
                .field("sketch_entity_id")
                .and_then(|v| v.text())
                == Ok("l1")
        })
        .unwrap();
    let v = |p: [i64; 3]| p.map(|i| Q::from_integer(i.into()));
    let mut req = TransverseProfileRequest {
        contour: "side".into(),
        profile: input.field("side").unwrap().clone(),
        sketch_feature: "lateral".into(),
        host_entry_face: "front".into(),
        entry_face_identity: f.lateral_entry_for_host_ordinal(face).unwrap(),
        frame: PocketFrame {
            origin: v([0, -25, 0]),
            x_axis: v([1, 0, 0]),
            y_axis: v([0, 0, 1]),
            normal: v([0, -1, 0]),
        },
        depth: Q::new(19.into(), 1.into()),
    };
    let mut deep = f.clone();
    let mut cut = req.clone();
    cut.depth = Q::from_integer(40.into());
    deep.set_local_transverse_profile(cut).unwrap();
    assert_shared_slopes(&deep, "side", 0);
    deep.body().validate_structure().unwrap();
    assert!(deep
        .body()
        .interfaces
        .iter()
        .any(|link| link.first.domain != link.second.domain));
    let volume = integral(&deep);
    eprintln!("native volume {volume}");
    assert!((volume - 167146.48387703078).abs() < 1.);
    let step = deep.body().export_step_split_edges().unwrap();
    assert!(step.len() < 1024 * 1024);
    // The projected knots previously exposed 798 short segments.
    assert_eq!(check_wires(&step), 76);
    assert_eq!(
        NativeFeature::from_json(&deep.to_json()).unwrap().body(),
        deep.body()
    );
    crossed_cap(&mut deep, volume);
    f.set_local_transverse_profile(req.clone()).unwrap();
    let saved = f.to_json();
    req.depth = Q::new(39.into(), 2.into());
    assert_eq!(
        f.set_local_transverse_profile(req).err(),
        Some("lateral_section_no_certified_separator")
    );
    assert_eq!(f.to_json(), saved);
    assert_eq!(NativeFeature::from_json(&saved).unwrap().body(), f.body());
}

// Integrate the native span determinants. The reference integrates the two
// original planar loops and the overlap independently (see capability note).
fn integral(f: &NativeFeature) -> f64 {
    integrate_order(f, 5)
}
fn integrate_order(f: &NativeFeature, n: usize) -> f64 {
    let q = solidcraft_trivariate::elasticity::gauss(n).unwrap();
    let mut total = 0.;
    for p in &f.body().parents {
        for cell in p.extract_bezier().unwrap() {
            let b = cell.block;
            let map = solidcraft_trivariate::bezier::RationalBezierMap::new(
                b.degrees,
                b.controls.iter().map(|h| h.map(|n| n as f64)).collect(),
            )
            .unwrap();
            for &(u, i) in &q {
                for &(v, j) in &q {
                    for &(w, k) in &q {
                        let [a, b, c] = map.evaluate([u, v, w]).unwrap().jacobian_columns;
                        let det: f64 = (0..3)
                            .map(|d| {
                                a[d] * (b[(d + 1) % 3] * c[(d + 2) % 3]
                                    - b[(d + 2) % 3] * c[(d + 1) % 3])
                            })
                            .sum();
                        assert!(det > 0.);
                        total += i * j * k * det;
                    }
                }
            }
        }
    }
    total
}

#[test]
#[ignore = "T3 crossed cubic profiles"]
fn seeded_synchronized_sweeps() {
    let mut seed = 0x9a6d9_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let scale = 1 + i % 2;
        let (mut f, mut req) = model(scale, i % 4 >= 2, (seed % 1000) as i64 - 500);
        req.depth = Q::new(((350 + (seed >> 32) % 80) * scale as u64).into(), 10.into());
        f.set_local_transverse_profile(req)
            .unwrap_or_else(|e| panic!("{i}: {e}"));
        let saved = f.body().to_json();
        let step = f.body().export_step_split_edges().unwrap();
        check_wires(&step);
        assert_eq!(saved, f.body().to_json());
        f.cap_edit("sketch1-outline", i % 2 == 0, round(scale as i128))
            .unwrap_or_else(|e| panic!("{i}: {e}"));
        f.body().validate_structure().unwrap();
        f.body().validate_interface_orientation().unwrap();
        check_opening(&f, "lateral-removal");
        opposite(&mut f, i % 2 != 0, scale as i128, "l1");
    }
}

// Each visible edge must have two opposite coedges. A fitting knot alone
// cannot create a selectable endpoint inside a single wall.
fn check_wires(step: &str) -> usize {
    let mut uses = std::collections::BTreeMap::new();
    let mut degree = std::collections::BTreeMap::new();
    for row in step.lines() {
        let refs = row
            .split('#')
            .skip(1)
            .map(|s| s.split(|c: char| !c.is_ascii_digit()).next().unwrap())
            .collect::<Vec<_>>();
        if row.contains(" = EDGE_CURVE(") {
            uses.insert(refs[0], vec![]);
            for v in &refs[1..3] {
                *degree.entry(*v).or_insert(0) += 1;
            }
        }
        if row.contains(" = ORIENTED_EDGE(") {
            uses.get_mut(refs[1]).unwrap().push(row.ends_with(".T.);"));
        }
    }
    assert!(uses.values().all(|u| u.len() == 2 && u[0] != u[1]));
    assert!(degree.values().all(|&d| d >= 3));
    uses.len()
}

fn round(r: i128) -> solidcraft_trivariate::edge_ops::EdgeOperation {
    use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
    EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: r,
            denominator: 1,
        },
    }
}
fn crossed_cap(f: &mut NativeFeature, volume: f64) {
    let before = f.to_json();
    assert!(f.cap_edit("sketch1-outline", true, round(16)).is_err());
    assert_eq!(before, f.to_json());
    f.cap_edit_entities(
        "sketch1-outline",
        true,
        round(2),
        (1..=4).map(|i| format!("l{i}")).collect(),
    )
    .unwrap();
    let pi = std::f64::consts::PI;
    // Integrate L*W - (L-2d)*(W-2d) with d=r-sqrt(r²-z²).
    let removed = 2. * (80.5 + 48.) * 4. * (1. - pi / 4.) - 32. * (5. / 3. - pi / 2.);
    let actual = volume - integral(f);
    eprintln!("removed {actual} expected {removed}");
    assert!((actual - removed).abs() < 0.01);
    assert_eq!(
        NativeFeature::from_json(&f.to_json()).unwrap().body(),
        f.body()
    );
    let view = f.body().export_step_split_edges().unwrap();
    eprintln!("view {}", view.len());
    assert!(check_wires(&view) < 400);
    check_opening(f, "side");
    let wall_pieces = view
        .lines()
        .filter(|l| l.contains("ADVANCED_FACE(") && l.contains("wall:band/"))
        .count();
    assert!((1..=5).contains(&wall_pieces));
    assert!(view.len() < 1024 * 1024);
    let mut bottom = f.clone();
    opposite(&mut bottom, false, 2, "l4");
    let expected = 48. * 4. * (1. - pi / 4.);
    assert!((actual + integral(&bottom) + expected - volume).abs() < 0.02);
    assert_eq!(
        NativeFeature::from_json(&bottom.to_json()).unwrap().body(),
        bottom.body()
    );
    let display = bottom.body().export_step_split_edges().unwrap();
    eprintln!("bottom display {} bytes", display.len());
    assert!(display.len() < 1024 * 1024);
}

fn check_opening(f: &NativeFeature, contour: &str) {
    let pick = f.pick_resolver().unwrap();
    let regions = f.body().split_edge_face_regions().unwrap();
    let face = |i: usize| &f.body().boundary_regions[regions[i]];
    let entry = (0..regions.len())
        .find(|&i| {
            face(i)
                .lineage
                .field("sketch_entity_id")
                .and_then(|v| v.text())
                == Ok("l1")
                && face(i).lineage.field("role").and_then(|v| v.text()) == Ok("lateral")
        })
        .unwrap();
    let mut matched = 0;
    for i in 0..regions.len() {
        let a = pick.transverse_opening(f, [entry, i]);
        assert_eq!(a, pick.transverse_opening(f, [i, entry]));
        if face(i).feature == format!("feature/{contour}/wall") {
            assert_eq!(a, Some(contour));
            matched += 1;
        } else {
            assert_eq!(a, None)
        }
    }
    assert!(matched > 0);
    assert_eq!(pick.transverse_opening(f, [entry, usize::MAX]), None);
}

fn opposite(f: &mut NativeFeature, upper: bool, radius: i128, entity: &str) {
    let before = f.to_json();
    let cap = f
        .body()
        .parents
        .iter()
        .filter(|v| v.degrees[2] > 1)
        .cloned()
        .collect::<Vec<_>>();
    assert!(!cap.is_empty());
    assert!(f
        .cap_edit_entities(
            "sketch1-outline",
            upper,
            round(radius * 100),
            vec![entity.into()]
        )
        .is_err());
    assert_eq!(before, f.to_json());
    f.cap_edit_entities("sketch1-outline", upper, round(radius), vec![entity.into()])
        .unwrap();
    for p in &cap {
        assert!(f.body().parents.contains(p));
    }
    f.body().validate_structure().unwrap();
    f.body().validate_interface_orientation().unwrap();
}

#[test]
#[ignore = "T3 varied crossed profiles and both operation types"]
fn varied_opposite_edges() {
    use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
    std::thread::scope(|s| {
        for batch in 0..4 {
            s.spawn(move || {
                let mut seed = 0x9d29328_u64;
                for i in 1..=50 {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    if i % 4 != batch {
                        continue;
                    }
                    let scale = 1 + (i / 4) % 2;
                    let (mut f, mut req) = varied(scale, i % 3 == 0, (seed % 100) as i64 - 50, i);
                    req.depth = Q::from_integer(((36 + i % 6) * scale).into());
                    let pick = edge_name(i, 1 + i % 4);
                    let upper = i % 5 < 2;
                    let size = RationalMeasure {
                        numerator: scale as i128,
                        denominator: if i % 3 == 0 { 4 } else { 2 },
                    };
                    let fillet = EdgeOperation::Fillet { radius_mm: size };
                    let chamfer = EdgeOperation::Chamfer {
                        setback_first_mm: size,
                        setback_second_mm: size,
                    };
                    let (first, second) = if (i / 8) % 2 == 0 {
                        (fillet, chamfer)
                    } else {
                        (chamfer, fillet)
                    };
                    eprintln!("shape {i} {pick} upper={upper}");
                    f.set_local_transverse_profile(req).unwrap();
                    assert_shared_slopes(&f, "lateral-removal", usize::from(i % 3 == 0));
                    f.cap_edit("sketch1-outline", !upper, first).unwrap();
                    let v = integral(&f);
                    let keep = f
                        .body()
                        .parents
                        .iter()
                        .filter(|p| {
                            f.body().boundary_regions.iter().any(|b| {
                                b.region.parent_id == p.id
                                    && matches!(
                                        b.lineage.field("role").and_then(|v| v.text()),
                                        Ok("cap_fillet" | "cap_chamfer")
                                    )
                            })
                        })
                        .cloned()
                        .collect::<Vec<_>>();
                    assert!(!keep.is_empty());
                    f.continue_cap("sketch1-outline", upper, second, vec![pick])
                        .unwrap();
                    assert!(keep.iter().all(|p| f.body().parents.contains(p)));
                    let length = if i % 2 == 0 { 69. } else { 46. } * scale as f64;
                    let r = size.numerator as f64 / size.denominator as f64;
                    let factor = if matches!(second, EdgeOperation::Fillet { .. }) {
                        1. - std::f64::consts::PI / 4.
                    } else {
                        0.5
                    };
                    assert!((v - integral(&f) - length * r * r * factor).abs() < 0.02);
                    f.body().validate_structure().unwrap();
                    f.body().validate_interface_orientation().unwrap();
                }
            });
        }
    });
}

// Compare one-sided homogeneous control differences, without converting
// the very short handles near a foreign projection extremum to floats.
fn assert_shared_slopes(f: &NativeFeature, contour: &str, axis: usize) {
    use num_traits::Signed;
    use std::collections::BTreeMap;
    let quantum = Q::new(1.into(), 1000000.into());
    let mut tips = BTreeMap::new();
    let mut checked = 0;
    for r in &f.body().boundary_regions {
        if r.feature != format!("feature/{contour}/wall") || r.region.axis != 1 {
            continue;
        }
        let p = f.body().parent(&r.region.parent_id).unwrap();
        if p.degrees != [3, 1, 1] {
            continue;
        }
        let row: Vec<_> = p
            .controls
            .chunks_exact(4)
            .map(|c| {
                let h = c[2 * usize::from(r.region.upper) + 1];
                [axis, 2].map(|k| Q::new(h[k].into(), h[3].into()))
            })
            .collect();
        let id = r.lineage.field("sketch_entity_id").unwrap().text().unwrap();
        for j in (0..row.len() - 1).step_by(3) {
            for (a, b) in [(j, j + 1), (j + 3, j + 2)] {
                let d = [0, 1].map(|k| &row[b][k] - &row[a][k]);
                if let Some(other) = tips.insert((id, row[a].clone()), d.clone()) {
                    // A true turning point connects two different branches.
                    if (d[0].abs() <= quantum || other[0].abs() <= quantum)
                        && &d[0] * &other[0] < Q::from_integer(0.into())
                    {
                        assert_eq!(&d[0] * &other[1], &d[1] * &other[0]);
                        checked += 1;
                    }
                }
            }
        }
    }
    assert!(checked > 0);
}

#[test]
#[ignore = "T3 spline opening transitions"]
fn turn_sweep() {
    use solidcraft_trivariate::edge_ops::{EdgeOperation::*, RationalMeasure};
    std::thread::scope(|s| {
        for batch in 0..4 {
            s.spawn(move || {
                for i in (1 + batch..=50).step_by(4) {
                    let scale = 1 + (i / 4) % 2;
                    let (mut f, mut req) = entry_model(i, scale);
                    req.depth = Q::from_integer(((36 + i % 6) * scale).into());
                    f.set_local_transverse_profile(req).unwrap();
                    let before = integral(&f);
                    let size = RationalMeasure {
                        numerator: scale as i128,
                        denominator: 10,
                    };
                    let op = if i % 3 == 0 {
                        Fillet { radius_mm: size }
                    } else {
                        Chamfer {
                            setback_first_mm: size,
                            setback_second_mm: size,
                        }
                    };
                    eprintln!("opening {i}");
                    f.cap_edit("side", true, op).unwrap();
                    let delta = (before - integral(&f)) / (scale as f64).powi(3);
                    eprintln!("delta {i} {delta}");
                    assert!((delta - removed_by_opening(0.1, i % 3 == 0)).abs() < 0.001);
                    f.body().validate_structure().unwrap();
                    f.body().validate_interface_orientation().unwrap();
                }
            });
        }
    });
}

fn transformed(
    mut recipe: solidcraft_trivariate::json::Json,
    height_mm: i64,
    variant: i64,
    scale: i64,
    turn: bool,
    offset: i64,
) -> NativeFeature {
    use solidcraft_trivariate::json::Json;
    let Json::Object(ref mut obj) = recipe else {
        unreachable!()
    };
    let height = Json::Number((height_mm * scale).to_string());
    obj.insert("height_mm".into(), height.clone());
    let transform = |contour: &mut Json, exterior: bool| {
        let Json::Object(c) = contour else {
            unreachable!()
        };
        if let Some(Json::Array(z)) = c.get_mut("z_interval_mm") {
            z[1] = height.clone();
        }
        let Some(Json::Array(rows)) = c.get_mut("nurbs_entities") else {
            unreachable!()
        };
        for (i, r) in rows.iter_mut().enumerate() {
            let Json::Object(curve) = r else {
                unreachable!()
            };
            if exterior && variant != 0 {
                curve.insert("id".into(), Json::String(edge_name(variant, i as i64 + 1)));
            }
            let Some(Json::Array(pts)) = curve.get_mut("controls") else {
                unreachable!()
            };
            for p in pts {
                let Json::Array(v) = p else { unreachable!() };
                let x =
                    v[0].number::<i64>().unwrap() * scale + offset * v[2].number::<i64>().unwrap();
                let y = v[1].number::<i64>().unwrap() * scale;
                let [x, y] = if turn { [-y, x] } else { [x, y] };
                v[0] = Json::Number(x.to_string());
                v[1] = Json::Number(y.to_string());
            }
        }
    };
    transform(obj.get_mut("outer").unwrap(), true);
    let Some(Json::Array(ops)) = obj.get_mut("operations") else {
        unreachable!()
    };
    transform(&mut ops[0], false);
    NativeFeature::new("perforated".into(), recipe).unwrap()
}

fn entry_model(i: i64, scale: i64) -> (NativeFeature, TransverseProfileRequest) {
    use solidcraft_trivariate::json::Json;
    let input = parse(include_str!("regressions/perforated_clearance.json")).unwrap();
    let turn = i % 3 == 0;
    let offset = i - 25;
    let f = transformed(
        input.field("base").unwrap().clone(),
        50 + i % 5,
        i,
        scale,
        turn,
        offset,
    );
    let mut profile = input.field("side").unwrap().clone();
    let Json::Object(side) = &mut profile else {
        unreachable!()
    };
    let Some(Json::Array(curves)) = side.get_mut("nurbs_entities") else {
        unreachable!()
    };
    for curve in curves {
        let Json::Object(c) = curve else {
            unreachable!()
        };
        let Some(Json::Array(ps)) = c.get_mut("controls") else {
            unreachable!()
        };
        for point in ps {
            let Json::Array(v) = point else {
                unreachable!()
            };
            for k in 0..2 {
                let shift = if k == 1 {
                    (i % 7 - 3) * v[2].number::<i64>().unwrap()
                } else {
                    0
                };
                v[k] = Json::Number(((v[k].number::<i64>().unwrap() + shift) * scale).to_string());
            }
        }
    }
    let id = edge_name(i, 1);
    let face = f
        .body()
        .split_edge_face_regions()
        .unwrap()
        .iter()
        .position(|&n| {
            f.body().boundary_regions[n]
                .lineage
                .field("sketch_entity_id")
                .and_then(|v| v.text())
                == Ok(id.as_str())
        })
        .unwrap();
    let v = |p: [i64; 3]| p.map(|n| Q::from_integer(n.into()));
    let req = TransverseProfileRequest {
        contour: "side".into(),
        profile,
        sketch_feature: "lateral".into(),
        host_entry_face: "front".into(),
        entry_face_identity: f.lateral_entry_for_host_ordinal(face).unwrap(),
        frame: PocketFrame {
            origin: v(if turn {
                [25 * scale, offset, 0]
            } else {
                [offset, -25 * scale, 0]
            }),
            x_axis: v(if turn { [0, 1, 0] } else { [1, 0, 0] }),
            y_axis: v([0, 0, 1]),
            normal: v(if turn { [1, 0, 0] } else { [0, -1, 0] }),
        },
        depth: Q::from_integer((40 * scale).into()),
    };
    (f, req)
}

// Integrate the area of a parallel collar. For a simple planar loop
// before offset self-contact the area increment is L d + pi d^2.
// L comes from the original cubic handles (independent of sweep fitting).
fn removed_by_opening(radius: f64, fillet: bool) -> f64 {
    let input = parse(include_str!("regressions/perforated_clearance.json")).unwrap();
    let mut length = 0.;
    let curves = input
        .field("side")
        .unwrap()
        .field("nurbs_entities")
        .unwrap()
        .items()
        .unwrap();
    for c in curves {
        let ps = c
            .field("controls")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|p| {
                let v = p.items().unwrap();
                [0, 1].map(|i| {
                    v[i].number::<i64>().unwrap() as f64 / v[2].number::<i64>().unwrap() as f64
                })
            })
            .collect::<Vec<_>>();
        let n = 8192;
        for i in 0..n {
            let t = (i as f64 + 0.5) / n as f64;
            let [dx, dy] = [0, 1].map(|k| {
                3. * ((1. - t).powi(2) * (ps[1][k] - ps[0][k])
                    + 2. * t * (1. - t) * (ps[2][k] - ps[1][k])
                    + t * t * (ps[3][k] - ps[2][k]))
            });
            length += dx.hypot(dy) / n as f64;
        }
    }
    let pi = std::f64::consts::PI;
    let (a, b) = if fillet {
        (1. - pi / 4., 5. / 3. - pi / 2.)
    } else {
        (0.5, 1. / 3.)
    };
    length * radius.powi(2) * a + pi * radius.powi(3) * b
}

#[test]
#[ignore = "T3 edited opening after a complete stock treatment"]
fn turn_after_perimeter() {
    let (mut f, mut req) = entry_model(25, 1);
    req.profile = parse(include_str!("regressions/perforated_clearance.json"))
        .unwrap()
        .field("side")
        .unwrap()
        .clone();
    req.depth = Q::from_integer(40.into());
    f.set_local_transverse_profile(req).unwrap();
    f.cap_edit("sketch1-outline", true, round(2)).unwrap();
    let saved = f.to_json();
    assert!(f.cap_edit("side", true, round(20)).is_err());
    assert_eq!(saved, f.to_json());
    let v = integrate_order(&f, 10);
    let r = solidcraft_trivariate::edge_ops::RationalMeasure {
        numerator: 1,
        denominator: 4,
    };
    f.continue_cap(
        "side",
        true,
        solidcraft_trivariate::edge_ops::EdgeOperation::Fillet { radius_mm: r },
        vec![],
    )
    .unwrap();
    assert_eq!(
        f.edits().last().unwrap().partition_change.name(),
        "repartitioned"
    );
    let delta = v - integrate_order(&f, 10);
    eprintln!("opening removed {delta}");
    assert!((delta - removed_by_opening(0.25, true)).abs() < 0.01);
    assert_eq!(f.definition_body().unwrap(), *f.body());
    assert_eq!(
        NativeFeature::from_json(&f.to_json()).unwrap().body(),
        f.body()
    );
    let step = f.body().export_step_split_edges().unwrap();
    check_wires(&step);
    assert!(step.len() < 1024 * 1024);
}

#[test]
#[ignore = "T3 alternate aperture shape and rollback"]
fn alternate_turn() {
    let (mut f, mut req) = varied(1, false, 0, 1);
    req.depth = Q::from_integer(36.into());
    f.set_local_transverse_profile(req).unwrap();
    let saved = f.to_json();
    for denominator in [4, 20, 100] {
        let mut next = f.clone();
        let r = solidcraft_trivariate::edge_ops::RationalMeasure {
            numerator: 1,
            denominator,
        };
        let result = next.cap_edit(
            "lateral-removal",
            true,
            solidcraft_trivariate::edge_ops::EdgeOperation::Fillet { radius_mm: r },
        );
        eprintln!("alternate {denominator} {:?}", result.as_ref().err());
        if denominator == 4 {
            assert_eq!(
                result.err(),
                Some("cap_treatment_offset_approximation_failed")
            );
            assert_eq!(next.to_json(), saved);
        } else {
            result.unwrap();
            next.body().validate_structure().unwrap();
            next.body().validate_interface_orientation().unwrap();
        }
    }
}

#[test]
#[ignore = "T3 alternate spline handles under coordinate changes"]
fn seeded_opening_handles() {
    use solidcraft_trivariate::edge_ops::{EdgeOperation::Fillet, RationalMeasure};
    std::thread::scope(|s| {
        for batch in 0..4 {
            s.spawn(move || {
                let mut seed = 0x5aaf_3c95_8072_u64;
                for i in 1..=50 {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    if i % 4 != batch {
                        continue;
                    }
                    let (mut f, mut req) = varied(1, i % 2 == 0, (seed % 100) as i64 - 50, i);
                    req.depth = Q::from_integer((36 + i % 6).into());
                    f.set_local_transverse_profile(req).unwrap();
                    let before = integral(&f);
                    let op = Fillet {
                        radius_mm: RationalMeasure {
                            numerator: 1,
                            denominator: 20,
                        },
                    };
                    f.cap_edit("lateral-removal", true, op)
                        .unwrap_or_else(|e| panic!("profile {i}: {e}"));
                    assert!(integral(&f) < before);
                    f.body().validate_structure().unwrap();
                    f.body().validate_interface_orientation().unwrap();
                }
            });
        }
    });
}

#[test]
#[ignore = "T3 balanced projection turns"]
fn seeded_balanced_turns() {
    std::thread::scope(|scope| {
        for batch in 0..4 {
            scope.spawn(move || {
                let mut seed = 0x9a6d9_u64 + batch as u64;
                for i in (batch..50).step_by(4) {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    let scale = 1 + i % 2;
                    let (mut f, mut req) = model(scale, i % 4 >= 2, (seed % 1000) as i64 - 500);
                    req.depth =
                        Q::new(((350 + (seed >> 32) % 80) * scale as u64).into(), 10.into());
                    f.set_balanced_transverse_profile(req.clone())
                        .unwrap_or_else(|e| panic!("{i}: {e}"));
                    f.body().validate_structure().unwrap();
                    f.body().validate_interface_orientation().unwrap();
                    let before = f.to_json();
                    req.depth = Q::from_integer((-1).into());
                    assert!(f.set_balanced_transverse_profile(req).is_err());
                    assert_eq!(before, f.to_json());
                    if i < 4 {
                        f.cap_edit("sketch1-outline", i % 2 == 0, round(scale as i128))
                            .unwrap();
                        let g = NativeFeature::from_json(&f.to_json()).unwrap();
                        assert_eq!(g.definition_body().unwrap().to_json(), f.body().to_json());
                        g.body().certified_spans(4096).unwrap();
                    }
                }
            });
        }
    });
}

fn mixed_cut(
    scale: i64,
    turn: bool,
    offset: i64,
    depth: i64,
) -> (NativeFeature, TransverseProfileRequest) {
    rectangular_cut(
        include_str!("regressions/perforated_mixed_spans.json"),
        scale,
        turn,
        offset,
        depth,
        38,
        [-11.5, 1.5, 8.5, 16.5],
    )
}
fn rectangular_cut(
    input: &str,
    scale: i64,
    turn: bool,
    offset: i64,
    depth: i64,
    twice_entry: i64,
    [l, r, b, t]: [f64; 4],
) -> (NativeFeature, TransverseProfileRequest) {
    let recipe = parse(input).unwrap();
    let f = transformed(recipe, 25, 0, scale, turn, offset);
    let face = f
        .body()
        .split_edge_face_regions()
        .unwrap()
        .iter()
        .position(|&i| {
            f.body().boundary_regions[i]
                .lineage
                .field("sketch_entity_id")
                .and_then(|v| v.text())
                == Ok("l1")
        })
        .unwrap();
    let corners =
        [[l, b], [r, b], [r, t], [l, t]].map(|[a, b]| [a * scale as f64, b * scale as f64, 1.]);
    let spans: Vec<_> = (0..4)
        .map(|i| vec![corners[i], corners[(i + 1) % 4]])
        .collect();
    let v = |p: [i64; 3]| p.map(|i| Q::from_integer(i.into()));
    let req = TransverseProfileRequest {
        contour: "lateral".into(),
        profile: closed_profile_from_spans(
            &spans,
            &["l5", "l6", "l7", "l8"].map(str::to_string),
            "lateral",
        )
        .unwrap(),
        sketch_feature: "side".into(),
        host_entry_face: "front".into(),
        entry_face_identity: f.lateral_entry_for_host_ordinal(face).unwrap(),
        frame: PocketFrame {
            origin: if turn {
                v([twice_entry * scale, 2 * offset, 0])
            } else {
                v([2 * offset, -twice_entry * scale, 0])
            }
            .map(|x| x / Q::from_integer(2.into())),
            x_axis: v(if turn { [0, 1, 0] } else { [1, 0, 0] }),
            y_axis: v([0, 0, 1]),
            normal: v(if turn { [1, 0, 0] } else { [0, -1, 0] }),
        },
        depth: Q::from_integer((depth * scale).into()),
    };
    (f, req)
}

#[test]
fn mixed_nurbs_floor_crosses_wall() {
    for depth in [24, 26] {
        let (mut f, req) = mixed_cut(1, false, 0, depth);
        f.set_local_transverse_profile(req).unwrap();
        let volume = integrate_order(&f, 6);
        // Original uncut B-spline, clipped to the tool rectangle. See
        // tests/references/crossed_sweep_volume.py.
        let expected = if depth == 24 {
            47009.55336931668
        } else {
            46803.56736614137
        };
        assert!((volume - expected).abs() < 0.5, "{volume}");
        for edge in ["l5", "l6", "l7", "l8"] {
            assert!(
                f.body().boundary_regions.iter().any(|r| r
                    .lineage
                    .field("sketch_entity_id")
                    .and_then(|v| v.text())
                    == Ok(edge)),
                "{edge}"
            );
        }
        f.body().certified_spans(4096).unwrap();
        let step = f.body().export_step_split_edges().unwrap();
        assert!(step.len() < 1024 * 1024);
        assert_eq!(
            NativeFeature::from_json(&f.to_json()).unwrap().body(),
            f.body()
        );
    }
}

fn mixed_variation(i: usize, seed: u64) {
    let scale = 1 + (i % 2) as i64;
    let (mut f, mut req) = mixed_cut(
        scale,
        i % 4 >= 2,
        (seed % 301) as i64 - 150,
        24 + (i % 3) as i64,
    );
    let extent = scale as f64;
    let l = -11.5 + (seed % 65) as f64 / 64.;
    let r = 1.5 + ((seed >> 10) % 97) as f64 / 64.;
    let z = 8.5 + ((seed >> 20) % 33) as f64 / 32.;
    let h = 16.5 + ((seed >> 32) % 49) as f64 / 32.;
    let p = |x: f64, y: f64, w: f64| [x * extent * w, y * extent * w, w];
    let a = p(l, z, 1.);
    let b = p(r, z, 1.);
    let c = p(r, h, 1.);
    let d = p(l, h, 1.);
    let weight = if i % 3 == 0 { 0.75 } else { 1. };
    let degree = 2 + i % 4;
    let mut lower = vec![a];
    for j in 1..degree {
        let t = j as f64 / degree as f64;
        lower.push(p(l + t * (r - l), z - 4. * t * (1. - t), weight));
    }
    lower.push(b);
    let mut spans = vec![lower, vec![b, c], vec![c, d], vec![d, a]];
    if i % 5 == 1 {
        for curve in &mut spans {
            curve.reverse()
        }
        spans.reverse();
    }
    req.profile = closed_profile_from_spans(
        &spans,
        &["a", "b", "c", "d"].map(str::to_string),
        &req.contour,
    )
    .unwrap();
    f.set_local_transverse_profile(req)
        .unwrap_or_else(|e| panic!("case {i}: {e}"));
    f.body().certified_spans(4096).unwrap();
    assert_eq!(
        NativeFeature::from_json(&f.to_json()).unwrap().body(),
        f.body()
    );
}

#[test]
fn mixed_nurbs_weighted_and_transformed() {
    for i in [0, 1, 2, 3] {
        mixed_variation(i, 7);
    }
}

#[test]
#[ignore = "T3 generated mixed-degree profile cuts"]
fn seeded_mixed_nurbs() {
    let mut seed = 0x5ca7_61b1_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        mixed_variation(i, seed);
    }
}

#[test]
fn mixed_nurbs_rollback_on_unsupported_wall() {
    let (mut f, mut req) = mixed_cut(1, false, 0, 24);
    let saved = f.to_json();
    let points = [
        [-10., 8., 1.],
        [1., 8., 1.],
        [1., 15., 1.],
        [-5., 15., 1.],
        [-5., 13., 1.],
        [-10., 13., 1.],
    ];
    let lines: Vec<_> = (0..points.len())
        .map(|i| vec![points[i], points[(i + 1) % points.len()]])
        .collect();
    req.profile = closed_profile_from_spans(
        &lines,
        &["a", "b", "c", "d", "e", "f"].map(str::to_string),
        &req.contour,
    )
    .unwrap();
    assert_eq!(
        f.set_local_transverse_profile(req).err(),
        Some("crossing_interior_jump")
    );
    assert_eq!(f.to_json(), saved);
}

#[test]
fn mixed_nurbs_quadrants() {
    let (mut f, mut req) = mixed_cut(1, false, 0, 26);
    // Rational quarter arcs with stationary projection at each tip.
    let controls = [
        (1, 0, 1),
        (1, 1, 1),
        (0, 2, 2),
        (-2, 2, 2),
        (-4, 0, 4),
        (-4, -4, 4),
        (0, -8, 8),
        (8, -8, 8),
        (16, 0, 16),
    ]
    .map(|(x, y, w)| [(4 * x - 4 * w) as f64, (4 * y + 12 * w) as f64, w as f64]);
    let arcs = (0..4)
        .map(|i| controls[2 * i..=2 * i + 2].to_vec())
        .collect::<Vec<_>>();
    req.profile = closed_profile_from_spans(
        &arcs,
        &["p", "q", "r", "s"].map(str::to_string),
        &req.contour,
    )
    .unwrap();
    f.set_local_transverse_profile(req).unwrap();
    f.body().certified_spans(4096).unwrap();
    f.body().export_step_split_edges().unwrap();
    assert_eq!(
        NativeFeature::from_json(&f.to_json()).unwrap().body(),
        f.body()
    );
}

fn mixed_cap_body(scale: i64, turn: bool, offset: i64, depth: i64) -> NativeFeature {
    let (mut f, req) = rectangular_cut(
        include_str!("regressions/perforated_mixed_cap.json"),
        scale,
        turn,
        offset,
        depth,
        57,
        [-16., 18.5, 12., 17.],
    );
    f.set_local_transverse_profile(req).unwrap();
    f
}
fn check_mixed_cap(
    f: &NativeFeature,
    upper: bool,
    chamfer: bool,
    i: usize,
    scale: i64,
    divisor: i128,
) {
    use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
    let d = RationalMeasure {
        numerator: scale as i128,
        denominator: divisor,
    };
    let op = if chamfer {
        EdgeOperation::Chamfer {
            setback_first_mm: d,
            setback_second_mm: d,
        }
    } else {
        EdgeOperation::Fillet { radius_mm: d }
    };
    let mut edited = f.clone();
    edited
        .cap_edit_entities("sketch1-outline", upper, op, vec![format!("l{}", i + 1)])
        .unwrap();
    let radius = scale as f64 / divisor as f64;
    let length = [65.5, 49.5][i % 2] * scale as f64;
    let area = radius
        * radius
        * if chamfer {
            0.5
        } else {
            1. - std::f64::consts::PI / 4.
        };
    let removed = integrate_order(f, 10) - integrate_order(&edited, 10);
    assert!(
        (removed / (length * area) - 1.).abs() < 1e-5,
        "{removed} expected {}",
        length * area
    );
    edited.body().validate_interface_orientation().unwrap();
    edited.body().certified_spans(4096).unwrap();
    if divisor == 4 {
        edited.body().export_step_split_edges().unwrap();
        assert_eq!(
            NativeFeature::from_json(&edited.to_json()).unwrap().body(),
            edited.body()
        );
    }
}

#[test]
fn mixed_cap_oriented_columns() {
    let mut f = mixed_cap_body(1, false, 0, 30);
    let (step, picker) = f.step_and_pick_resolver().unwrap();
    // Match the host operand guard. FILE_NAME in the header records export time.
    let independent = f.body().export_step_split_edges().unwrap();
    assert!(step.split_once("DATA;").unwrap().1 == independent.split_once("DATA;").unwrap().1);
    let separate = f.pick_resolver().unwrap();
    let n = f.body().split_edge_face_regions().unwrap().len();
    for a in 0..n {
        for b in a + 1..n {
            assert_eq!(picker.resolve_cap([a, b]), separate.resolve_cap([a, b]));
        }
    }
    let before = f.to_json();
    assert!(f.cap_edit("sketch1-outline", true, round(8)).is_err());
    assert_eq!(f.to_json(), before);
    for i in 0..4 {
        check_mixed_cap(&f, i < 2, i % 2 == 1, i, 1, 4);
    }
}

#[test]
#[ignore = "T3 end treatments after mixed crossed sweeps"]
fn seeded_mixed_cap_columns() {
    std::thread::scope(|s| {
        for batch in 0..4 {
            s.spawn(move || {
                let mut seed = 0x5eab_2026_u64;
                for i in 0..50 {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    if i % 4 != batch {
                        continue;
                    }
                    let scale = 1 + (i / 4 % 2) as i64;
                    let f = mixed_cap_body(scale, i % 3 == 0, (seed % 301) as i64 - 150, 30);
                    check_mixed_cap(
                        &f,
                        i % 8 < 4,
                        i % 5 < 2,
                        i % 4,
                        scale,
                        1 + ((seed >> 26) % 4) as i128,
                    );
                }
            });
        }
    });
}

#[test]
fn mixed_cap_complete_perimeters() {
    let (mut f, req) = mixed_cut(1, false, 0, 24);
    f.set_local_transverse_profile(req).unwrap();
    f.cap_edit("sketch1-outline", true, round(1)).unwrap();
    opposite(&mut f, false, 1, "l2");
    assert_eq!(
        NativeFeature::from_json(&f.to_json()).unwrap().body(),
        f.body()
    );
}
