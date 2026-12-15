use num_rational::BigRational as Q;
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::Json,
    nurbs_body::NurbsBody,
    section_patches::{
        section_recipe_from_spans, transverse_profile_cut, BlindPocketRequest, CircularBlindPocket,
        NativeFeature, PocketEntry, PocketFrame,
    },
};

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}
fn xyz(p: [i64; 3]) -> [Q; 3] {
    p.map(|n| q(n, 1))
}
fn polygon(v: &[[f64; 2]]) -> Vec<Vec<[f64; 3]>> {
    (0..v.len())
        .map(|i| {
            [v[i], v[(i + 1) % v.len()]]
                .map(|[x, y]| [x, y, 1.])
                .to_vec()
        })
        .collect()
}
fn recipe(spans: &[Vec<[f64; 3]>], height: f64, id: &str) -> Json {
    let edges = (0..spans.len())
        .map(|i| format!("e{i}"))
        .collect::<Vec<_>>();
    section_recipe_from_spans(spans, &edges, height, id).unwrap()
}
fn face_frame(s: usize, size: i64, offset: [i64; 2]) -> (PocketFrame, String) {
    let [x, y] = offset;
    let (o, u, n, side) = match s {
        0 => ([x, y, 0], [1, 0, 0], [0, -1, 0], 0),
        1 => ([x + size, y, 0], [0, 1, 0], [1, 0, 0], 1),
        2 => ([x + size, y + size, 0], [-1, 0, 0], [0, 1, 0], 2),
        _ => ([x, y + size, 0], [0, -1, 0], [-1, 0, 0], 3),
    };
    (
        PocketFrame {
            origin: xyz(o),
            x_axis: xyz(u),
            y_axis: xyz([0, 0, 1]),
            normal: xyz(n),
        },
        format!(r#"["stock-op","lateral","e{side}"]"#),
    )
}
fn stock(size: i64, off: [i64; 2], pocket: bool) -> NativeFeature {
    let [x, y] = off.map(|v| v as f64);
    let side = size as f64;
    let base = recipe(
        &polygon(&[[x, y], [x + side, y], [x + side, y + side], [x, y + side]]),
        side,
        "stock",
    );
    let mut f = NativeFeature::new("plate".into(), base).unwrap();
    if pocket {
        f.blind_pocket(BlindPocketRequest {
            pocket: CircularBlindPocket {
                contour: "bore".into(),
                operation_id: "bore-op".into(),
                entity: "circle".into(),
                centre: [q(2 * off[0] + size, 2), q(2 * off[1] + size, 2)],
                radius: q(size, 8),
                depth: q(size, 4),
                entry: PocketEntry::Upper,
            },
            frame: PocketFrame {
                origin: xyz([0; 3]),
                x_axis: xyz([1, 0, 0]),
                y_axis: xyz([0, 1, 0]),
                normal: xyz([0, 0, 1]),
            },
            sketch_feature: "sketch".into(),
            entities: vec!["circle".into()],
            host_entry_face: "anchored".into(),
            entry_face_identity: r#"["stock-op","cap_end",null]"#.into(),
            entry_region: None,
            target_parent_hint: None,
        })
        .unwrap();
        f.cap_edit(
            "bore",
            true,
            EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: i128::from(size),
                    denominator: 128,
                },
            },
        )
        .unwrap();
    }
    f
}
fn profile(cx: f64, cy: f64, w: f64, rounded: bool) -> Json {
    let mut s = polygon(&[
        [cx - w, cy - w],
        [cx + w, cy - w],
        [cx + w, cy + w],
        [cx - w, cy + w],
    ]);
    if rounded {
        for (i, line) in s.iter_mut().enumerate() {
            let [x0, y0, _] = line[0];
            let [x1, y1, _] = line[1];
            let b = [[0., -w / 4.], [w / 4., 0.], [0., w / 4.], [-w / 4., 0.]][i];
            line.insert(1, [(x0 + x1) / 2. + b[0], (y0 + y1) / 2. + b[1], 1.]);
        }
    }
    recipe(&s, 1., "tool").field("outer").unwrap().clone()
}
fn cut(
    f: &NativeFeature,
    side: usize,
    size: i64,
    offset: [i64; 2],
    p: &Json,
    depth: Q,
) -> Result<NurbsBody, &'static str> {
    let (frame, face) = face_frame(side, size, offset);
    let previous = f
        .edits()
        .iter()
        .map(|e| e.operation.clone())
        .collect::<Vec<_>>();
    transverse_profile_cut(
        f.body(),
        f.section(),
        &previous,
        p.field("id")?.text()?,
        &face,
        &frame,
        &depth,
        p,
    )
}
#[test]
fn separated_orthogonal_spline_preserves_the_old_pocket_and_fillet() {
    let f = stock(8, [0, 0], true);
    let before = f.body().clone();
    let p = profile(1., 2., 0.4375, true);
    let b = cut(&f, 3, 8, [0, 0], &p, q(1, 2)).unwrap();
    for role in ["blind_floor", "cap_fillet", "pocket_floor"] {
        assert!(
            b.boundary_regions
                .iter()
                .any(|r| r.lineage.field("role").and_then(Json::text) == Ok(role)),
            "{role}"
        );
    }
    b.validate_structure().unwrap();
    b.validate_interface_orientation().unwrap();
    assert!(b
        .export_step_split_edges()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
    assert_eq!(before, *f.body());
}
#[test]
fn centered_rectangle_has_an_axial_separator_and_closed_step() {
    let f = stock(8, [0, 0], true);
    let p = profile(4., 2., 0.5, false);
    let b = cut(&f, 3, 8, [0, 0], &p, q(1, 2)).unwrap();
    assert!(b
        .export_step_split_edges()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
}
#[test]
fn crossing_tool_refuses_atomically() {
    let f = stock(8, [0, 0], true);
    let p = profile(4., 7., 0.5, true);
    let digest = f.revision();
    assert!(cut(&f, 0, 8, [0, 0], &p, q(8, 1)).is_err());
    assert_eq!(f.revision(), digest);
}
#[test]
fn seeded_translated_rotated_and_scaled_closed_profiles() {
    let mut state = 0x5e46d134u64;
    for i in 0..50 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let s = 8 << (i % 2);
        let offset = [(state >> 50) as i64 % 12 - 6, (state >> 43) as i64 % 16 - 8];
        let side = i % 4;
        let f = stock(s, offset, i % 5 == 0);
        let width = (2 + (state >> 24) % 3) as f64 / 64. * s as f64;
        let p = profile(
            s as f64 / 8.,
            s as f64 * (2. + ((state >> 40) % 3) as f64) / 8.,
            width,
            i % 2 == 0,
        );
        let depth = if i % 3 == 0 { q(s, 1) } else { q(s, 16) };
        let b = cut(&f, side, s, offset, &p, depth).unwrap_or_else(|e| panic!("case {i}: {e}"));
        b.validate_structure().unwrap();
        b.validate_interface_orientation().unwrap();
    }
}

#[test]
fn public_entry_point_rejects_mismatched_names_and_malformed_nurbs() {
    let f = stock(8, [0, 0], false);
    let (frame, face) = face_frame(0, 8, [0, 0]);
    let p = profile(1., 2., 0.5, false);
    assert_eq!(
        transverse_profile_cut(
            f.body(),
            f.section(),
            &[],
            "other",
            &face,
            &frame,
            &q(1, 2),
            &p
        )
        .unwrap_err(),
        "transverse_profile_identity_mismatch"
    );
    let mut invalid = p.clone();
    let Json::Object(ref mut obj) = invalid else {
        unreachable!()
    };
    let Some(Json::Array(rows)) = obj.get_mut("nurbs_entities") else {
        unreachable!()
    };
    let Json::Object(first) = &mut rows[0] else {
        unreachable!()
    };
    first.insert("knots".into(), Json::Array(Vec::new()));
    let prior = f.revision();
    assert!(cut(&f, 0, 8, [0, 0], &invalid, q(1, 2)).is_err());
    assert_eq!(f.revision(), prior);
}

#[test]
fn desktop_periodic_spline_and_rounded_rectangle_keep_partial_side_intervals() {
    let source = stock(8, [0, 0], true);
    let (mut frame, face) = face_frame(3, 8, [0, 0]);
    frame.origin = xyz([0; 3]);
    let previous = source
        .edits()
        .iter()
        .map(|e| e.operation.clone())
        .collect::<Vec<_>>();
    for text in [
        include_str!("regressions/transverse_profile/spline-profile.json"),
        include_str!("regressions/transverse_profile/rounded-profile.json"),
    ] {
        let p = solidcraft_trivariate::json::parse(text).unwrap();
        let body = transverse_profile_cut(
            source.body(),
            source.section(),
            &previous,
            p.field("id").unwrap().text().unwrap(),
            &face,
            &frame,
            &q(1, 2),
            &p,
        )
        .unwrap();
        body.validate_structure().unwrap();
        assert!(body
            .export_step_split_edges()
            .unwrap()
            .contains("MANIFOLD_SOLID_BREP"));
    }
}

#[test]
fn crossing_rational_wall_and_floor_uses_the_union_of_voids() {
    // All these right triangles are scaled copies of a rational point on
    // the unit circle. Decimal input is exactly representable at QUANTUM.
    let mut random = 0x5f17_d9b3_u64;
    for i in 0..50usize {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        let size = 8 * (1 + i % 3) as i64;
        let offset = [(i % 7) as i64 - 4, 2 * (i % 9) as i64 - 7];
        let f = stock(size, offset, true);
        let s = size as f64;
        let y = s / 2.;
        let floor = 3. * s / 4.;
        let radius = s / 8.;
        let sine = |bit: u32| {
            if (random >> bit) & 1u64 == 0u64 {
                0.6
            } else {
                0.8
            }
        };
        let ys = [y - radius * sine(16), y + radius * sine(30)];
        let zs = [
            floor - s * (1 + (random >> 29) % 4) as f64 / 64.,
            floor + s * (1 + (random >> 37) % 4) as f64 / 64.,
        ];
        let v = [
            [ys[0], zs[0]],
            [ys[1], zs[0]],
            [ys[1], zs[1]],
            [ys[0], zs[1]],
        ];
        let p = recipe(&polygon(&v), 1., "tool")
            .field("outer")
            .unwrap()
            .clone();
        let body = cut(&f, i % 4, size, offset, &p, q(size, 2))
            .unwrap_or_else(|e| panic!("case {i}: {e}"));
        body.validate_structure().unwrap();
        for role in [
            "blind_floor",
            "blind_wall",
            "cap_fillet",
            "pocket_wall",
            "pocket_floor",
        ] {
            assert!(body.boundary_regions.iter().any(|r| r
                .lineage
                .field("role")
                .and_then(Json::text)
                == Ok(role)));
        }
        if i < 4 {
            assert!(body
                .export_step_split_edges()
                .unwrap()
                .contains("MANIFOLD_SOLID_BREP"));
        }
    }
}

#[test]
fn crossing_irrational_event_preserves_circle_and_cutter_anchors() {
    let f = stock(8, [0, 0], true);
    let profile = recipe(
        &polygon(&[[3.5, 5.75], [4.5, 5.75], [4.5, 6.25], [3.5, 6.25]]),
        1.,
        "tool",
    )
    .field("outer")
    .unwrap()
    .clone();
    let body = cut(&f, 0, 8, [0, 0], &profile, q(4, 1)).unwrap();
    body.validate_structure().unwrap();
    let approximated: Vec<_> = body
        .boundary_regions
        .iter()
        .filter(|r| {
            r.metadata.field("construction").and_then(Json::text)
                == Ok("shared_rational_circular_contact")
        })
        .collect();
    assert!(!approximated.is_empty());
    assert!(body
        .export_step_split_edges()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
}

fn bounded_crossing_cases(side: usize) {
    let mut random = 0x8173_b24c_u64;
    for i in 0..50usize {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        if i % 4 != side {
            continue;
        }
        let size = [4_i64, 6, 8][i % 3];
        let offset = [
            ((random >> 25) % 7) as i64 - 3,
            ((random >> 46) % 7) as i64 - 3,
        ];
        let s = size as f64;
        let y = s / 2.;
        let floor = 3. * s / 4.;
        let lower = y - s / 16.;
        let upper = y + if random & 8 == 0 {
            s / 16.
        } else {
            3. * s / 40.
        };
        let z0 = floor - s * (1 + (random >> 32) % 2) as f64 / 32.;
        let z1 = floor + s * (1 + (random >> 42) % 2) as f64 / 32.;
        let f = stock(size, offset, true);
        let profile = recipe(
            &polygon(&[[lower, z0], [upper, z0], [upper, z1], [lower, z1]]),
            1.,
            "tool",
        )
        .field("outer")
        .unwrap()
        .clone();
        let body = cut(&f, side, size, offset, &profile, q(size, 2))
            .unwrap_or_else(|e| panic!("case {i}: {e}"));
        body.validate_structure().unwrap();
        assert!(body.boundary_regions.iter().any(|r| r
            .metadata
            .field("construction")
            .and_then(Json::text)
            == Ok("shared_rational_circular_contact")));
        if i < 4 {
            assert!(body
                .export_step_split_edges()
                .unwrap()
                .contains("MANIFOLD_SOLID_BREP"));
        }
    }
}

#[test]
fn bounded_crossing_side_zero() {
    bounded_crossing_cases(0);
}
#[test]
fn bounded_crossing_side_one() {
    bounded_crossing_cases(1);
}
#[test]
fn bounded_crossing_side_two() {
    bounded_crossing_cases(2);
}
#[test]
fn bounded_crossing_side_three() {
    bounded_crossing_cases(3);
}

#[test]
fn crossing_on_a_planner_built_l_stock_preserves_its_external_neighbor() {
    let v = [
        [0., 0.],
        [15., 0.],
        [15., 5.],
        [10., 5.],
        [10., 10.],
        [0., 10.],
    ];
    let mut f = NativeFeature::new("plate".into(), recipe(&polygon(&v), 10., "stock")).unwrap();
    let pristine = f.body().clone();
    assert_eq!(pristine.parents.len(), 2);
    let pocket = BlindPocketRequest {
        pocket: CircularBlindPocket {
            contour: "bore".into(),
            operation_id: "bore-op".into(),
            entity: "circle".into(),
            centre: [q(5, 1), q(15, 2)],
            radius: q(1, 1),
            depth: q(2, 1),
            entry: PocketEntry::Upper,
        },
        frame: PocketFrame {
            origin: xyz([0; 3]),
            x_axis: xyz([1, 0, 0]),
            y_axis: xyz([0, 1, 0]),
            normal: xyz([0, 0, 1]),
        },
        sketch_feature: "circle-sketch".into(),
        entities: vec!["circle".into()],
        host_entry_face: "anchored".into(),
        entry_face_identity: r#"["stock-op","cap_end",null]"#.into(),
        entry_region: None,
        target_parent_hint: None,
    };
    let prior = f.blind_pocket(pocket).unwrap();
    f.cap_edit(
        "bore",
        true,
        EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: 1,
                denominator: 16,
            },
        },
    )
    .unwrap();
    if let Ok(name) = std::env::var("SOLIDCRAFT_CROSSING_L_WITNESS") {
        std::fs::write(
            format!("{name}-source.step"),
            f.body().export_step_split_edges().unwrap(),
        )
        .unwrap();
    }
    let untouched = pristine
        .parents
        .iter()
        .find(|p| p.id != prior.target_parent)
        .unwrap();
    let coords = [[4.4, 7.5], [5.6, 7.5], [5.6, 8.5], [4.4, 8.5]];
    let profile = recipe(&polygon(&coords), 1., "tool")
        .field("outer")
        .unwrap()
        .clone();
    let id = profile.field("id").unwrap().text().unwrap().to_string();
    let cut = solidcraft_trivariate::section_patches::TransverseProfileRequest {
        contour: id,
        sketch_feature: "lateral-sketch".into(),
        host_entry_face: "attached-to-arm".into(),
        entry_face_identity: r#"["stock-op","lateral","e4"]"#.into(),
        frame: PocketFrame {
            origin: xyz([10, 10, 0]),
            x_axis: xyz([-1, 0, 0]),
            y_axis: xyz([0, 0, 1]),
            normal: xyz([0, 1, 0]),
        },
        depth: q(5, 2),
        profile,
    };
    let ops = f
        .edits()
        .iter()
        .map(|edit| edit.operation.clone())
        .collect::<Vec<_>>();
    let compact = solidcraft_trivariate::section_patches::transverse_profile_cut_compact(
        f.body(),
        f.section(),
        &ops,
        &cut.contour,
        &cut.entry_face_identity,
        &cut.frame,
        &cut.depth,
        &cut.profile,
    )
    .unwrap();
    assert_eq!(compact.parent(&untouched.id).unwrap(), untouched);
    assert_eq!(compact.parents.len(), 28);
    assert!(compact
        .export_step_split_edges()
        .unwrap()
        .contains("MANIFOLD_SOLID_BREP"));
    f.set_transverse_profile(cut).unwrap();
    assert_eq!(f.body().parent(&untouched.id).unwrap(), untouched);
    assert_eq!(
        pristine
            .boundary_regions
            .iter()
            .filter(|r| r.region.parent_id == untouched.id)
            .collect::<Vec<_>>(),
        f.body()
            .boundary_regions
            .iter()
            .filter(|r| r.region.parent_id == untouched.id)
            .collect::<Vec<_>>()
    );
    assert_eq!(f.definition_body().unwrap(), *f.body());
    let step = f.body().export_step_split_edges().unwrap();
    assert!(step.contains("MANIFOLD_SOLID_BREP"));
    if let Ok(name) = std::env::var("SOLIDCRAFT_CROSSING_L_WITNESS") {
        std::fs::write(format!("{name}.step"), step).unwrap();
        std::fs::write(format!("{name}.json"), f.to_json().to_string()).unwrap();
    }
    let before = f.body().clone();
    let result = f
        .through_cut(solidcraft_trivariate::section_patches::ThroughCutRequest {
            cut: solidcraft_trivariate::section_patches::ThroughCut {
                contour: "remote-bore".into(),
                operation_id: "remote-op".into(),
                entity: "remote-circle".into(),
                centre: [q(25, 2), q(5, 2)],
                radius: q(1, 2),
            },
            sketch_feature: "remote-sketch".into(),
            entities: vec!["remote-circle".into()],
            upper: true,
        })
        .unwrap();
    assert_eq!(result.index, 3);
    for parent in &before.parents {
        if parent.id != untouched.id {
            assert_eq!(f.body().parent(&parent.id).unwrap(), parent);
        }
    }
    assert_eq!(f.definition_body().unwrap(), *f.body());
}

#[test]
fn seeded_exact_and_bounded_connected_crossings() {
    let mut random = 0xf8b5_399a_u64;
    let mut admitted = [0; 2];
    let mut capacity_refusals = 0;
    for i in 0..100usize {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        let s = [1, 2][i % 2];
        let shifted = [
            ((random >> 24) % 9) as i64 - 4,
            ((random >> 51) % 8) as i64 - 3,
        ];
        let outline = [[0, 0], [15, 0], [15, 5], [10, 5], [10, 10], [0, 10]].map(|[x, y]| {
            let [x, y] = match i % 4 {
                0 => [x, y],
                1 => [-y, x],
                2 => [-x, -y],
                _ => [y, -x],
            };
            [(s * x + shifted[0]) as f64, (s * y + shifted[1]) as f64]
        });
        let mut f = NativeFeature::new(
            "plate".into(),
            recipe(&polygon(&outline), (10 * s) as f64, "stock"),
        )
        .unwrap();
        let base = f.body().clone();
        let target = base
            .parents
            .iter()
            .find(|p| p.shape == [2; 3])
            .expect("single-span L arm");
        let neighbor = base.parents.iter().find(|p| p.id != target.id).unwrap();
        let link = &base.interfaces[0];
        let joined = if link.first.parent_id == target.id {
            &link.first
        } else {
            &link.second
        };
        let outside = base
            .boundary_regions
            .iter()
            .find(|r| {
                r.region.parent_id == target.id
                    && r.region.axis == joined.axis
                    && r.region.upper != joined.upper
            })
            .unwrap();
        let bbox: [[Q; 2]; 2] = std::array::from_fn(|k| {
            let row = target
                .controls
                .iter()
                .map(|h| q(h[k], h[3]))
                .collect::<Vec<_>>();
            [
                row.iter().min().unwrap().clone(),
                row.iter().max().unwrap().clone(),
            ]
        });
        let centre: [Q; 2] = std::array::from_fn(|k| (&bbox[k][0] + &bbox[k][1]) / q(2, 1));
        let end = usize::from(outside.region.upper);
        let mut idx = [0usize; 3];
        idx[joined.axis] = end;
        let h = target.controls[(idx[0] * 2 + idx[1]) * 2 + idx[2]];
        let axis = (0..2)
            .find(|&k| {
                target
                    .controls
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| ((i >> (2 - joined.axis)) & 1) == end)
                    .all(|(_, p)| q(p[k], p[3]) == q(h[k], h[3]))
            })
            .unwrap();
        let mut normal = [0; 3];
        normal[axis] = if q(h[axis], h[3]) > centre[axis] {
            1
        } else {
            -1
        };
        let mut origin = [centre[0].clone(), centre[1].clone(), q(0, 1)];
        origin[axis] = q(h[axis], h[3]);
        let depth = (&origin[axis] - &centre[axis]) * q(normal[axis], 1);
        let req = BlindPocketRequest {
            pocket: CircularBlindPocket {
                contour: "bore".into(),
                operation_id: "bore-op".into(),
                entity: "circle".into(),
                centre,
                radius: q(s, 1),
                depth: q(2 * s, 1),
                entry: PocketEntry::Upper,
            },
            frame: PocketFrame {
                origin: xyz([0; 3]),
                x_axis: xyz([1, 0, 0]),
                y_axis: xyz([0, 1, 0]),
                normal: xyz([0, 0, 1]),
            },
            sketch_feature: "circle-sketch".into(),
            entities: vec!["circle".into()],
            host_entry_face: "anchored".into(),
            entry_face_identity: r#"["stock-op","cap_end",null]"#.into(),
            entry_region: None,
            target_parent_hint: None,
        };
        f.blind_pocket(req).unwrap();
        if i % 2 == 0 {
            f.cap_edit(
                "bore",
                true,
                EdgeOperation::Fillet {
                    radius_mm: RationalMeasure {
                        numerator: i128::from(s),
                        denominator: 16,
                    },
                },
            )
            .unwrap();
        }
        let v = s as f64;
        let width = (if random & 8 == 0 { 0.6 } else { 0.5 }) * v;
        let z0 = (8. - (1 + (random >> 19) % 4) as f64 / 8.) * v;
        let z1 = (8. + (1 + (random >> 33) % 4) as f64 / 8.) * v;
        let rectangle = [[-width, z0], [width, z0], [width, z1], [-width, z1]];
        let profile = recipe(&polygon(&rectangle), 1., "tool")
            .field("outer")
            .unwrap()
            .clone();
        let entity = outside
            .lineage
            .field("sketch_entity_id")
            .unwrap()
            .text()
            .unwrap();
        let request = solidcraft_trivariate::section_patches::TransverseProfileRequest {
            contour: profile.field("id").unwrap().text().unwrap().into(),
            sketch_feature: "lateral".into(),
            host_entry_face: "arm".into(),
            entry_face_identity: format!(r#"["stock-op","lateral","{entity}"]"#),
            frame: PocketFrame {
                origin,
                x_axis: xyz([-normal[1], normal[0], 0]),
                y_axis: xyz([0, 0, 1]),
                normal: xyz(normal),
            },
            depth,
            profile,
        };
        let bounded = random & 8 != 0;
        let old_revision = f.revision();
        match f.set_transverse_profile(request) {
            Ok(_) => admitted[usize::from(bounded)] += 1,
            Err("rational homogeneous net exceeds i64") if bounded && s == 2 => {
                assert_eq!(f.revision(), old_revision);
                capacity_refusals += 1;
                continue;
            }
            Err(error) => panic!("generated connected case {i}: {error}"),
        }

        assert_eq!(f.body().parent(&neighbor.id).unwrap(), neighbor);
        f.body().validate_structure().unwrap();
        if i % 13 == 0 {
            assert_eq!(f.definition_body().unwrap(), *f.body());
        }
    }
    assert!(admitted.iter().all(|count| *count >= 20));
    assert!(admitted.iter().sum::<usize>() >= 50);
    eprintln!(
        "connected corpus: exact {}, bounded {}, i64 refusals {}",
        admitted[0], admitted[1], capacity_refusals
    );
}

/// Compare all homogeneous coefficients after exact axial restriction.
/// This oracle includes the fillet, whose complete rational map must survive.
fn assert_same_crossed_maps(layered: &NurbsBody, compact: &NurbsBody) {
    use solidcraft_trivariate::nurbs_volume::NurbsVolume;
    let height = |p: &NurbsVolume, end: usize| {
        let h = p.controls[end * (p.shape[2] - 1)];
        q(h[2], h[3])
    };
    for old in &layered.parents {
        let column = old.id.rsplit_once('/').unwrap().0;
        let h = [height(old, 0), height(old, 1)];
        let candidates: Vec<_> = compact
            .parents
            .iter()
            .filter(|p| {
                p.id.rsplit_once('/').unwrap().0 == column
                    && height(p, 0) <= h[0]
                    && height(p, 1) >= h[1]
            })
            .collect();
        let [p] = candidates.as_slice() else {
            panic!("missing or overlapping run for {}", old.id)
        };
        assert_eq!(p.shape, old.shape);
        if p.shape[2] != 2 {
            assert_eq!(p.controls, old.controls);
            continue;
        }
        let lo = height(p, 0);
        let dz = height(p, 1) - &lo;
        for (pair, expected) in p.controls.chunks_exact(2).zip(old.controls.chunks_exact(2)) {
            for j in 0..2 {
                let t = (&h[j] - &lo) / &dz;
                let got: [Q; 4] = std::array::from_fn(|k| {
                    q(pair[0][k], 1) * (q(1, 1) - &t) + q(pair[1][k], 1) * &t
                });
                // One common homogeneous gauge for the entire net.
                for k in 0..4 {
                    assert_eq!(
                        &got[k] * q(old.controls[0][3], 1),
                        q(expected[j][k], 1) * q(p.controls[0][3], 1)
                    );
                }
            }
        }
    }
}

#[test]
fn compact_crossing_preserves_the_layered_maps() {
    compare_crossings(false);
}

#[test]
fn crossed_chamfer_preserves_the_conical_opening() {
    compare_crossings(true);
}

fn compare_crossings(bevel: bool) {
    let mut random = 0xbfb5_d562_u64;
    for i in 0..50usize {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        let size = 8 * (1 + i % 3) as i64;
        let s = size as f64;
        let offset = [(i % 7) as i64 - 3, (i % 11) as i64 - 5];
        let mut f = stock(size, offset, true);
        let lip = bevel || i % 3 != 0;
        if bevel {
            let d = RationalMeasure {
                numerator: size.into(),
                denominator: 128,
            };
            f.cap_edit(
                "bore",
                true,
                EdgeOperation::Chamfer {
                    setback_first_mm: d,
                    setback_second_mm: d,
                },
            )
            .unwrap();
        }
        if !lip {
            f.remove_cap("bore", true).unwrap();
        }
        let lo = s * (0.5 - if random & 8 == 0 { 0.075 } else { 0.0625 });
        let hi = s * 0.575;
        let bottom = 0.75 * s - s * (1 + (random >> 31) % 3) as f64 / 64.;
        let top = 0.75 * s + s * (1 + (random >> 39) % 3) as f64 / 64.;
        let p = recipe(
            &polygon(&[[lo, bottom], [hi, bottom], [hi, top], [lo, top]]),
            1.,
            "tool",
        )
        .field("outer")
        .unwrap()
        .clone();
        let (frame, face) = face_frame(i % 4, size, offset);
        let previous = f
            .edits()
            .iter()
            .map(|e| e.operation.clone())
            .collect::<Vec<_>>();
        let compact = solidcraft_trivariate::section_patches::transverse_profile_cut_compact(
            f.body(),
            f.section(),
            &previous,
            p.field("id").unwrap().text().unwrap(),
            &face,
            &frame,
            &q(size, 2),
            &p,
        )
        .unwrap_or_else(|e| panic!("case {i}: {e}"));
        let legacy = cut(&f, i % 4, size, offset, &p, q(size, 2)).unwrap();
        assert_eq!(compact.parents.len(), if lip { 27 } else { 17 });
        assert!(compact.parents.len() < legacy.parents.len());
        assert_same_crossed_maps(&legacy, &compact);
        if bevel {
            let mut count = 0;
            for face in &compact.boundary_regions {
                if face.lineage.field("role").and_then(Json::text) != Ok("cap_chamfer") {
                    continue;
                }
                count += 1;
                let p = compact.parent(&face.region.parent_id).unwrap();
                for i in [0, p.shape[0] - 1] {
                    for j in 0..2 {
                        let [x, y, z, w] = p.controls[i * p.shape[1] * 2 + j];
                        let dx = q(x, w) - q(2 * offset[0] + size, 2);
                        let dy = q(y, w) - q(2 * offset[1] + size, 2);
                        let radius = q(size, 8) + q(j as i64 * size, 128);
                        assert_eq!(&dx * &dx + &dy * &dy, &radius * &radius);
                        assert_eq!(q(z, w), q(size, 1) - q((1 - j) as i64 * size, 128));
                    }
                }
            }
            assert!(count > 0);
        }
        if i < 4 {
            assert!(compact
                .export_step_split_edges()
                .unwrap()
                .contains("MANIFOLD_SOLID_BREP"));
        }
    }
}

#[test]
fn analysis_on_native_history_preserves_subsequent_cuts_and_treatment_replay() {
    use solidcraft_trivariate::mechanical_job::{
        solve_certified_polynomial_native, SingularQuadrature,
    };
    use solidcraft_trivariate::section_patches::TransverseProfileRequest;

    let mut feature = stock(8, [0, 0], true);
    let initial = feature.to_json();
    let job = solidcraft_trivariate::json::parse(
        r#"{
        "schema":"solidcraft_mechanical_job_v1",
        "material":{"young_mpa":210000,"poisson":0.3},"formulation":"displacement","order":4,
        "plan":{"schema":"adaptive_refinement_plan_v1","max_depth":0,"max_cells":256,"steps":[]},
        "supports":[{"select":{"feature":"start"},"components":[0,1,2]}],
        "loads":[{"select":{"feature":"end"},"vector_mpa":[0.25,0,1]}]
    }"#,
    )
    .unwrap();
    let analyze = |current: &NativeFeature| {
        let saved = current.revision();
        let solution = solve_certified_polynomial_native(
            &current.to_json(),
            &job,
            SingularQuadrature::Auto,
            false,
        )
        .unwrap();
        let desktop = solidcraft_trivariate::mechanical_job::solve_desktop_polynomial(
            &current.to_json(),
            &job,
            SingularQuadrature::Auto,
            0,
            false,
        )
        .unwrap();
        let value = |data: &solidcraft_trivariate::json::Json, key: &str| {
            data.field(key).unwrap().number::<f64>().unwrap()
        };
        assert!(solution.field("target_relative_residual").is_err());
        assert!(value(&solution, "relative_residual") <= 1e-12);
        assert_eq!(value(&desktop, "target_relative_residual"), 1e-11);
        assert!(value(&desktop, "relative_residual") <= 1e-11);
        let reference = value(&solution, "strain_energy_n_mm");
        assert!((value(&desktop, "strain_energy_n_mm") / reference - 1.).abs() < 1e-9);
        assert_eq!(saved, current.revision());
        assert_eq!(
            solution
                .field("parents")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            current.body().parents.len()
        );
        assert!(
            solution
                .field("strain_energy_n_mm")
                .unwrap()
                .number::<f64>()
                .unwrap()
                > 0.
        );
        solution.field("cells").unwrap().number::<usize>().unwrap()
    };
    assert_eq!(feature.body().parents.len(), 5);
    assert_eq!(analyze(&feature), 13);

    let (frame, entry_face_identity) = face_frame(0, 8, [0, 0]);
    let coords = [[3.4, 5.75], [4.6, 5.75], [4.6, 6.5], [3.4, 6.5]];
    let profile = recipe(&polygon(&coords), 1., "tool")
        .field("outer")
        .unwrap()
        .clone();
    let cut = TransverseProfileRequest {
        contour: profile.field("id").unwrap().text().unwrap().into(),
        profile,
        sketch_feature: "lateral-sketch".into(),
        host_entry_face: "attached".into(),
        entry_face_identity,
        frame,
        depth: q(4, 1),
    };

    feature.set_transverse_profile(cut.clone()).unwrap();
    assert_eq!(feature.edits().len(), 3);
    assert!(analyze(&feature) >= feature.body().parents.len());

    let smaller = EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: 1,
            denominator: 32,
        },
    };
    let mut reopened = NativeFeature::from_json(&feature.to_json()).unwrap();
    reopened.cap_edit("bore", true, smaller).unwrap();
    let mut direct = NativeFeature::from_json(&initial).unwrap();
    direct.cap_edit("bore", true, smaller).unwrap();
    direct.set_transverse_profile(cut.clone()).unwrap();
    assert_eq!(direct.revision(), reopened.revision());
    assert_eq!(reopened.definition_body().unwrap(), *reopened.body());
    assert_ne!(feature.revision(), reopened.revision());
    let size = RationalMeasure {
        numerator: 1,
        denominator: 32,
    };
    let bevel = EdgeOperation::Chamfer {
        setback_first_mm: size,
        setback_second_mm: size,
    };
    reopened.cap_edit("bore", true, bevel).unwrap();
    let mut fresh = NativeFeature::from_json(&initial).unwrap();
    fresh.cap_edit("bore", true, bevel).unwrap();
    fresh.set_transverse_profile(cut).unwrap();
    assert_eq!(fresh.revision(), reopened.revision());
    assert!(reopened.body().export_step_split_edges().is_ok());
    assert!(analyze(&reopened) > 0);
}

#[test]
fn isolated_stock_contours_after_crossing() {
    use solidcraft_trivariate::section_patches::TransverseProfileRequest;
    let mut seed = 0x8c375b5_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let size = [4, 6, 8][i % 3];
        let off = [(seed % 9) as i64 - 4, ((seed >> 8) % 7) as i64 - 3];
        let mut f = stock(size, off, true);
        let (frame, entry_face_identity) = face_frame(i % 4, size, off);
        let w = if seed & 128 == 0 { 0.6 } else { 0.5 };
        let pts = [[4. - w, 5.75], [4. + w, 5.75], [4. + w, 6.5], [4. - w, 6.5]]
            .map(|xy| xy.map(|v| v * size as f64 / 8.));
        let profile = recipe(&polygon(&pts), 1., "tool")
            .field("outer")
            .unwrap()
            .clone();
        f.set_transverse_profile(TransverseProfileRequest {
            contour: profile.field("id").unwrap().text().unwrap().into(),
            profile,
            sketch_feature: "lateral".into(),
            host_entry_face: "attached".into(),
            entry_face_identity,
            frame,
            depth: q(size, 2),
        })
        .unwrap_or_else(|e| panic!("input {i}: {e}"));
        let before = f.body().clone();
        let upper = i / 4 % 2 == 0;
        if i == 0 {
            let large = EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: size.into(),
                    denominator: 4,
                },
            };
            assert!(f.cap_edit("stock-outline", upper, large).is_err());
            assert_eq!(f.body(), &before);
        }
        let d = RationalMeasure {
            numerator: size.into(),
            denominator: if seed & 256 == 0 { 32 } else { 64 },
        };
        let op = if i / 8 % 2 == 0 {
            EdgeOperation::Fillet { radius_mm: d }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: d,
                setback_second_mm: d,
            }
        };
        f.cap_edit("stock-outline", upper, op)
            .unwrap_or_else(|e| panic!("case {i}: {e}"));
        let b = f.body();
        // The disk under the pocket and the old axial partition survive.
        assert!(
            before
                .parents
                .iter()
                .filter(|p| p.id.contains("/disk/"))
                .count()
                > 0
        );
        for p in &before.parents {
            let new = b.parents.iter().find(|q| q.id == p.id).unwrap();
            assert_eq!(p.knots, new.knots);
            if p.id.contains("/disk/") {
                assert_eq!(p, new);
            }
        }
        assert_eq!(b.parents.len(), 38);
        b.validate_interface_orientation().unwrap();
        if i % 8 == 0 {
            let copy = b.clone();
            let shape = b.conforming_partition_shape(4096).unwrap();
            assert!(
                shape
                    .values()
                    .map(|a| a.iter().product::<usize>())
                    .sum::<usize>()
                    > b.parents.len()
            );
            b.export_step_split_edges().unwrap();
            assert_eq!(b, &copy);
            let restored = NativeFeature::from_json(&f.to_json()).unwrap();
            assert_eq!(restored.definition_body().unwrap(), copy);
        }
    }
}

#[test]
fn selective_perimeters_after_crossing() {
    check_selective(false, false, false);
}

#[test]
fn local_perimeters_after_crossing() {
    check_selective(true, false, false);
}

#[test]
fn three_incident_stock_edges() {
    check_selective(true, true, false);
}

#[test]
fn passage_rounds_after_crossing() {
    check_selective(true, false, true);
}

fn check_selective(local: bool, junction: bool, passage: bool) {
    use solidcraft_trivariate::section_patches::TransverseProfileRequest;
    let mut seed = 0x9acf3_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let size = [4, 6, 8][i % 3];
        let off = [(seed % 9) as i64 - 4, ((seed >> 8) % 7) as i64 - 3];
        let mut f = stock(size, off, true);
        let (frame, entry_face_identity) = face_frame(i % 4, size, off);
        let w = if seed & 128 == 0 { 0.6 } else { 0.5 };
        let pts = [[4. - w, 5.75], [4. + w, 5.75], [4. + w, 6.5], [4. - w, 6.5]]
            .map(|xy| xy.map(|v| v * size as f64 / 8.));
        let profile = recipe(&polygon(&pts), 1., "tool")
            .field("outer")
            .unwrap()
            .clone();
        let request = TransverseProfileRequest {
            contour: profile.field("id").unwrap().text().unwrap().into(),
            profile,
            sketch_feature: "lateral".into(),
            host_entry_face: "attached".into(),
            entry_face_identity,
            frame,
            depth: q(size, 2),
        };
        if local {
            f.set_local_transverse_profile(request).unwrap();
            let outer: Vec<_> = f
                .body()
                .boundary_regions
                .iter()
                .filter(|r| r.feature == "outer/stock-outline")
                .collect();
            assert!(!outer.is_empty());
            for face in outer {
                let p = f.body().parent(&face.region.parent_id).unwrap();
                assert!(p.id.contains("/collar/"));
                assert_eq!(p.degrees[2], 1);
                assert_eq!(p.shape[2], 2);
            }
            f.body().validate_interface_orientation().unwrap();
        } else {
            f.set_transverse_profile(request).unwrap();
        }
        let upper = i / 4 % 2 == 0;
        let d = RationalMeasure {
            numerator: size.into(),
            denominator: 32,
        };
        let op = if i / 8 % 2 == 0 {
            EdgeOperation::Fillet { radius_mm: d }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: d,
                setback_second_mm: d,
            }
        };
        if passage {
            let old = f.body().clone();
            let support = |axis, side| {
                old.boundary_regions
                    .iter()
                    .find(|face| {
                        face.region.axis == axis
                            && face.region.upper == side
                            && face.lineage.field("role").and_then(|v| v.text())
                                == Ok("pocket_wall")
                            && old.parent(&face.region.parent_id).unwrap().shape == [2; 3]
                            && face.region.parent_id.contains("/collar/")
                    })
                    .unwrap()
            };
            let floor = support(2, upper);
            let wall = support(0, i / 8 % 2 == 0);
            let key = [
                floor.feature.clone(),
                floor.region.parent_id.clone(),
                wall.region.parent_id.clone(),
            ];
            let fillet = |denominator| EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: size.into(),
                    denominator,
                },
            };
            let saved = f.to_json();
            assert!(f.passage_round(key.clone(), fillet(1)).is_err());
            assert_eq!(saved, f.to_json());
            f.passage_round(key.clone(), fillet(80))
                .unwrap_or_else(|e| panic!("case {i}: {e}"));
            assert_eq!(f.body().parents.len(), old.parents.len() + 1);
            assert!(f.body().parents.starts_with(&old.parents));
            let saved = f.to_json();
            assert!(f.passage_round(key, fillet(80)).is_err());
            assert_eq!(saved, f.to_json());
            if i < 8 || i % 10 == 0 {
                assert_eq!(
                    NativeFeature::from_json(&saved)
                        .unwrap()
                        .definition_body()
                        .unwrap(),
                    *f.body()
                );
                f.body().export_step_split_edges().unwrap();
            }
            continue;
        }
        if junction {
            let old = f.body().clone();
            let k = (i / 3) % 4;
            let ids = vec![format!("e{k}"), format!("e{}", (k + 1) % 4)];
            let cap = if i % 5 == 1 { None } else { Some(upper) };
            if i == 0 {
                let saved = f.to_json();
                for bad in [
                    vec!["e0".into(), "e2".into()],
                    vec!["e0".into(), "e0".into()],
                    vec!["missing".into(), "e0".into()],
                ] {
                    assert!(f.stock_junction("stock-outline", bad, cap, op).is_err());
                    assert_eq!(saved, f.to_json());
                }
            }
            f.stock_junction("stock-outline", ids, cap, op)
                .unwrap_or_else(|e| panic!("corner {i}: {e}"));
            assert_eq!(old.parents.len(), f.body().parents.len());
            for p in &old.parents {
                if !p.id.contains("/collar/") {
                    assert_eq!(p, f.body().parent(&p.id).unwrap());
                }
            }
            f.body().validate_interface_orientation().unwrap();
            if i % 5 == 0 || i < 5 {
                let restored = NativeFeature::from_json(&f.to_json()).unwrap();
                assert_eq!(&restored.definition_body().unwrap(), f.body());
                f.body().export_step_split_edges().unwrap();
            }
            continue;
        }
        let mask = 1 + i % 14;
        let selected: Vec<_> = (0..4)
            .filter(|j| mask & (1 << j) != 0)
            .map(|j| format!("e{j}"))
            .collect();
        if i == 0 {
            let saved = f.to_json();
            assert!(f
                .cap_edit_entities("stock-outline", upper, op, vec!["absent".into()])
                .is_err());
            assert_eq!(f.to_json(), saved);
        }
        f.cap_edit_entities("stock-outline", upper, op, selected.clone())
            .unwrap_or_else(|e| panic!("case {i}: {e}"));
        let treated: std::collections::BTreeSet<_> = f
            .body()
            .boundary_regions
            .iter()
            .filter(|r| {
                r.feature == "outer/stock-outline"
                    && matches!(
                        r.lineage.field("role").unwrap().text().unwrap(),
                        "cap_chamfer" | "cap_fillet"
                    )
            })
            .map(|r| {
                r.lineage
                    .field("sketch_entity_id")
                    .unwrap()
                    .text()
                    .unwrap()
                    .to_string()
            })
            .collect();
        assert_eq!(treated.into_iter().collect::<Vec<_>>(), selected);
        if i < 5 {
            f.body().export_step_split_edges().unwrap();
            let restored = NativeFeature::from_json(&f.to_json()).unwrap();
            assert_eq!(&restored.definition_body().unwrap(), f.body());
        }
    }
}

#[test]
fn selective_stock_replacement_and_stale_selection() {
    let mut f = stock(8, [0, 0], false);
    let op = EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: 1,
            denominator: 4,
        },
    };
    f.cap_edit_entities("stock-outline", true, op, vec!["e1".into()])
        .unwrap();
    let mut reopened = NativeFeature::from_json(&f.to_json()).unwrap();
    reopened
        .cap_edit_entities(
            "stock-outline",
            true,
            op,
            vec!["e2".into(), "e0".into(), "e2".into()],
        )
        .unwrap();
    let mut direct = stock(8, [0, 0], false);
    direct
        .cap_edit_entities("stock-outline", true, op, vec!["e0".into(), "e2".into()])
        .unwrap();
    assert_eq!(reopened.revision(), direct.revision());
    for ids in [vec![], vec!["e0"], vec!["e0", "e0"], vec!["e0", "e3"]] {
        let mut data = reopened.to_json();
        let Json::Object(map) = &mut data else {
            panic!()
        };
        let Some(Json::Array(edits)) = map.get_mut("edits") else {
            panic!()
        };
        let Json::Object(edit) = &mut edits[0] else {
            panic!()
        };
        edit.insert(
            "entities".into(),
            Json::Array(ids.into_iter().map(|s| Json::String(s.into())).collect()),
        );
        assert!(NativeFeature::from_json(&data).is_err());
    }
}

#[test]
fn successive_original_stock_edges() {
    let mut seed = 0x1234_u64;
    let op = |round: bool, n: i128| {
        let d = RationalMeasure {
            numerator: n,
            denominator: 16,
        };
        if round {
            EdgeOperation::Fillet { radius_mm: d }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: d,
                setback_second_mm: d,
            }
        }
    };
    for i in 0..50usize {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let size = [4, 6, 8][i % 3];
        let off = [(seed % 9) as i64 - 4, ((seed >> 8) % 7) as i64 - 3];
        let mut f = stock(size, off, false);
        let a = i % 4;
        let b = (a + 1) % 4;
        let upper = i / 4 % 2 == 0;
        let (first, second) = match i / 8 % 5 {
            0 => (op(true, 2), op(true, 2)),
            1 => (op(false, 2), op(false, 3)),
            2 => (op(true, 2), op(false, 3)),
            3 => (op(false, 3), op(true, 2)),
            _ => (op(true, 2), op(false, 2)),
        };
        let apply = |f: &mut NativeFeature, id, kind| {
            f.continue_cap("stock-outline", upper, kind, vec![format!("e{id}")])
        };
        apply(&mut f, a, first).unwrap();
        let mut f = NativeFeature::from_json(&f.to_json()).unwrap();
        if i == 0 {
            let original = f.to_json();
            assert!(apply(&mut f, b, op(true, 0)).is_err());
            assert!(apply(&mut f, b, op(false, 1)).is_err());
            assert_eq!(f.to_json(), original);
        }
        apply(&mut f, b, second).unwrap_or_else(|e| panic!("case {i}: {e}"));
        let restored = NativeFeature::from_json(&f.to_json()).unwrap();
        assert_eq!(restored.definition_body().unwrap(), *f.body());
        assert_eq!(f.edits().len(), if first == second { 1 } else { 2 });
        f.body().export_step_split_edges().unwrap();
        let mut other = stock(size, off, false);
        apply(&mut other, b, second).unwrap();
        apply(&mut other, a, first).unwrap();
        if first == second
            || matches!(first, EdgeOperation::Fillet { .. })
            || matches!(second, EdgeOperation::Fillet { .. })
        {
            assert_eq!(other.body(), f.body());
        }
    }
}

#[test]
fn unequal_stock_rounds() {
    let mut seed = 0x9fe5_u64;
    for i in 0..50usize {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let size = [4, 6, 8][i % 3];
        let off = [(seed % 9) as i64 - 4, ((seed >> 8) % 7) as i64 - 3];
        let mut f = stock(size, off, false);
        let mut reverse = f.clone();
        let upper = i / 4 % 2 == 0;
        let apply = |body: &mut NativeFeature, side: usize, n: i128| {
            let radius_mm = RationalMeasure {
                numerator: n * size as i128,
                denominator: 128,
            };
            body.continue_cap(
                "stock-outline",
                upper,
                EdgeOperation::Fillet { radius_mm },
                vec![format!("e{}", side % 4)],
            )
        };
        let large = if seed & 128 == 0 { 4 } else { 3 };
        apply(&mut f, i, 2).unwrap();
        apply(&mut f, i + 1, large).unwrap_or_else(|e| panic!("case {i}: {e}"));
        apply(&mut reverse, i + 1, large).unwrap();
        apply(&mut reverse, i, 2).unwrap();
        assert_eq!(f.body(), reverse.body());
        let reload = NativeFeature::from_json(&f.to_json()).unwrap();
        assert_eq!(reload.definition_body().unwrap(), *f.body());
        f.body().validate_interface_orientation().unwrap();
        if i < 4 {
            f.body().export_step_split_edges().unwrap();
        }
        let saved = f.to_json();
        assert!(apply(&mut f, i + 2, 1).is_err());
        assert_eq!(saved, f.to_json());
    }
}

fn window(
    i: usize,
    size: i64,
    off: [i64; 2],
    name: &str,
    z: [f64; 2],
    depth: Q,
    w: f64,
) -> solidcraft_trivariate::section_patches::TransverseProfileRequest {
    let (frame, entry_face_identity) = face_frame(i % 4, size, off);
    let pts = [
        [4. - w, z[0]],
        [4. + w, z[0]],
        [4. + w, z[1]],
        [4. - w, z[1]],
    ]
    .map(|p| p.map(|x| x * size as f64 / 8.));
    let profile = recipe(&polygon(&pts), 1., name)
        .field("outer")
        .unwrap()
        .clone();
    solidcraft_trivariate::section_patches::TransverseProfileRequest {
        contour: profile.field("id").unwrap().text().unwrap().into(),
        profile,
        sketch_feature: name.into(),
        host_entry_face: "attached".into(),
        entry_face_identity,
        frame,
        depth,
    }
}

#[test]
fn three_windows_and_cap() {
    for i in 0..4 {
        let size = 8;
        let off = [1, -3];
        let mut f = stock(size, off, true);
        let w = if i % 2 == 0 { 0.6 } else { 0.5 };
        let cut = |name, z, d| window(i, size, off, name, z, q(d, 8), w);
        for (name, z, d) in [
            ("lower", [5.75, 6.25], 30),
            ("higher", [7., 7.5], 34),
            ("middle", [6.5, 6.75], 32),
        ] {
            f.set_local_transverse_profile(cut(name, z, d))
                .unwrap_or_else(|e| panic!("{i} {name} {e}"));
        }
        if let Some(dir) = std::env::var_os("SCT_WINDOW_OUTPUT") {
            let dir = std::path::Path::new(&dir);
            std::fs::write(
                dir.join(format!("windows-{i}.step")),
                f.body().export_step_split_edges().unwrap(),
            )
            .unwrap();
            std::fs::write(
                dir.join(format!("windows-{i}.json")),
                f.to_json().to_string(),
            )
            .unwrap();
        }
        let initial = f.revision();
        assert!(f
            .set_local_transverse_profile(cut("overlap", [6.625, 7.25], 32))
            .is_err());
        assert_eq!(f.revision(), initial);
        for name in ["lower", "higher", "middle"] {
            let wall = format!("feature/{name}-outline/wall");
            assert!(
                f.body().boundary_regions.iter().any(|r| r.feature == wall),
                "{wall}"
            );
        }
        let d = RationalMeasure {
            numerator: 1,
            denominator: 8,
        };
        let op = if i < 2 {
            EdgeOperation::Fillet { radius_mm: d }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: d,
                setback_second_mm: d,
            }
        };
        f.cap_edit("stock-outline", true, op).unwrap();
        let copy = NativeFeature::from_json(&f.to_json()).unwrap();
        assert_eq!(copy.definition_body().unwrap(), *f.body());
        assert!(f
            .body()
            .export_step_split_edges()
            .unwrap()
            .contains("MANIFOLD_SOLID_BREP"));
    }
}

#[test]
#[ignore = "extended multi-opening cap qualification"]
fn seeded_windows() {
    let mut seed = 0x5ca1723_u64;
    for i in 0..64 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        window_pair(i, seed);
    }
}

fn window_pair(i: usize, seed: u64) {
    let s = [4, 8, 12, 16][i / 4 % 4];
    let off = [(seed % 13) as i64 - 6, ((seed >> 10) % 15) as i64 - 7];
    let mut f = stock(s, off, true);
    let w = if seed & 128 == 0 { 0.6 } else { 0.5 };
    let mut requests = [
        window(
            i,
            s,
            off,
            "a",
            [5.75, 6.25],
            q(s * (30 + ((seed >> 8) % 5) as i64), 64),
            w,
        ),
        window(i, s, off, "b", [6.5, 7.], q(s * 17, 32), w),
    ];
    if i % 2 == 1 {
        requests.reverse();
    }
    for req in requests {
        f.set_local_transverse_profile(req)
            .unwrap_or_else(|e| panic!("case {i}: {e}"));
    }
    let before = f.body().clone();
    let d = RationalMeasure {
        numerator: s.into(),
        denominator: 64,
    };
    let op = if i / 2 % 2 == 0 {
        EdgeOperation::Fillet { radius_mm: d }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: d,
            setback_second_mm: d,
        }
    };
    f.cap_edit("stock-outline", i / 4 % 2 == 0, op)
        .unwrap_or_else(|e| panic!("cap {i}: {e}"));
    f.body().validate_interface_orientation().unwrap();
    for p in before.parents.iter().filter(|p| !p.id.contains("/collar/")) {
        assert_eq!(f.body().parent(&p.id).unwrap(), p);
    }
}
