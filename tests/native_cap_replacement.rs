//! Two cap operations and replacement of the earlier record on one parent.
use solidcraft_trivariate::{
    edge_ops::{request::design_face_name, *},
    embedded_edge_edit::audit_operand,
    interchange,
    json::Json,
    nurbs_body::NurbsBody,
};
#[allow(dead_code)]
#[path = "references/embedded_edge_corpus.rs"]
mod corpus;

fn operation(round: bool, radius: i128) -> EdgeOperation {
    let size = RationalMeasure {
        numerator: radius,
        denominator: 2,
    };
    if round {
        EdgeOperation::Fillet { radius_mm: size }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: size,
            setback_second_mm: size,
        }
    }
}
fn request(model: &Json, role: &str, round: bool, ticks: i128) -> EdgeTreatmentRequest {
    EdgeTreatmentRequest {
        operand: model.clone(),
        operation: operation(round, ticks),
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::OuterCapEdges {
                design_face: design_face_name("stock-op", role, None),
                lateral_faces: [0, 1, 2, 3].map(|n| {
                    design_face_name("stock-op", "lateral", Some(&format!("stock-edge-{n}")))
                }),
            },
            include_tangent_chain: None,
        },
    }
}
fn apply(model: &Json, role: &str, round: bool, ticks: i128) -> (Json, ConstructionReport) {
    match treat_edges(request(model, role, round, ticks)) {
        EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!("{role}: {code:?} {details:?}")
        }
    }
}

// Compare every stored homogeneous polynomial coefficient of the entire
// protected band, after common degree elevation and a single constant gauge.
fn same_band(previous: &NurbsBody, next: &NurbsBody, role: &str) {
    let region = &previous
        .boundary_regions
        .iter()
        .find(|r| r.lineage.field("role").and_then(Json::text) == Ok(role))
        .unwrap()
        .region;
    let a = region.axis;
    let (p, q) = (
        previous.parent(&region.parent_id).unwrap(),
        next.parent(&region.parent_id).unwrap(),
    );
    assert_eq!(previous.parents.len(), 1);
    assert_eq!(next.parents.len(), 1);
    let common = p.degrees[a].max(q.degrees[a]);
    let band = |p: &solidcraft_trivariate::nurbs_volume::NurbsVolume| {
        let p = p.elevate_degree(a, common).unwrap();
        let end = usize::from(region.upper);
        let domain = p.domain().unwrap();
        let mut matches = p
            .extract_bezier()
            .unwrap()
            .into_iter()
            .filter(|cell| cell.domain[a][end] == domain[a][end]);
        let result = matches.next().unwrap();
        assert!(matches.next().is_none());
        result
    };
    let (left, right) = (band(p), band(q));
    assert_eq!(left.domain, right.domain);
    assert_eq!(left.block.degrees, right.block.degrees);
    let (w1, w2) = (
        i128::from(left.block.controls[0][3]),
        i128::from(right.block.controls[0][3]),
    );
    for (x, y) in left.block.controls.iter().zip(&right.block.controls) {
        assert_eq!(x.map(|v| i128::from(v) * w2), y.map(|v| i128::from(v) * w1));
    }
    // Semantic regions of the inherited blend and the cap retain their domains.
    let before = previous
        .boundary_regions
        .iter()
        .filter(|r| {
            r.region == *region
                || r.lineage.field("role").and_then(Json::text) == Ok("treatment") && {
                    let axial = (0..3)
                        .filter(|b| *b != r.region.axis)
                        .position(|b| b == a)
                        .unwrap();
                    r.region.domain[axial] == left.domain[a]
                }
        })
        .collect::<Vec<_>>();
    assert_eq!(before.len(), 5);
    assert!(before.iter().all(|r| next.boundary_regions.contains(r)));
}

fn material_loss(round: bool, r: f64) -> f64 {
    let (first, second) = if round {
        let pi = std::f64::consts::PI;
        (r * r * (1. - pi / 4.), r.powi(3) * (5. / 3. - pi / 2.))
    } else {
        (r * r / 2., r.powi(3) / 3.)
    };
    2. * (28. + 36.) * first - 4. * second
}
fn check_delta(report: &ConstructionReport, expected: f64) {
    let value = |v: RationalMeasure| v.numerator as f64 / v.denominator as f64;
    let delta: f64 = report
        .chains
        .iter()
        .map(|c| value(c.signed_volume_change_mm3))
        .sum();
    let bound: f64 = report
        .chains
        .iter()
        .filter_map(|c| c.signed_volume_error_bound_mm3)
        .map(value)
        .sum();
    assert_eq!(report.chains.len(), 4);
    assert!(
        (delta - expected).abs() <= bound + 1e-12,
        "{delta} vs {expected}, bound {bound}"
    );
}

#[test]
fn replacing_first_cap_preserves_the_complete_opposite_band_and_reports_relative_volume() {
    let sharp = interchange::build(&corpus::polygon(
        "stock",
        &[[0, 0], [28, 0], [28, 36], [0, 36]],
    ))
    .unwrap();
    for (a, b, round) in [
        ("cap_start", "cap_end", false),
        ("cap_end", "cap_start", true),
    ] {
        let (first, ra) = apply(&sharp, a, round, 4);
        let (two, rb) = apply(&first, b, !round, 3);
        same_band(
            &audit_operand(&first).unwrap(),
            &audit_operand(&two).unwrap(),
            a,
        );
        let (changed, rc) = apply(&two, a, !round, 2);
        let final_body = audit_operand(&changed).unwrap();
        same_band(&audit_operand(&two).unwrap(), &final_body, b);
        check_delta(&ra, -material_loss(round, 2.));
        check_delta(&rb, -material_loss(!round, 1.5));
        check_delta(&rc, material_loss(round, 2.) - material_loss(!round, 1.));
        assert_eq!(
            changed.field("operations").unwrap().items().unwrap().len(),
            2
        );
        let (new_first, _) = apply(&sharp, a, !round, 2);
        assert_eq!(apply(&new_first, b, !round, 3).0, changed);
        for ticks in [13, 14] {
            // equal to the remaining 6.5 mm, then above.
            match treat_edges(request(&changed, a, false, ticks)) {
                EdgeTreatmentOutcome::Refused {
                    previous_model,
                    code,
                    ..
                } => {
                    assert_eq!(code, RefusalCode::SizeExceedsLocalLimit);
                    assert_eq!(previous_model, changed);
                }
                EdgeTreatmentOutcome::Accepted { .. } => {
                    panic!("opposite bands consumed the remaining wall")
                }
            }
        }
    }
}

fn one_wall(
    model: &Json,
    role: &str,
    wall: usize,
    round: bool,
    ticks: i128,
) -> EdgeTreatmentRequest {
    let mut r = request(model, role, round, ticks);
    r.selection.target = SelectionTarget::Edge {
        adjacent_design_faces: [
            design_face_name("stock-op", role, None),
            design_face_name("stock-op", "lateral", Some(&format!("stock-edge-{wall}"))),
        ],
        piece_index: 0,
    };
    r
}

fn check_single_band(body: &NurbsBody, wall: usize, round: bool) {
    use num_rational::BigRational as Q;
    use solidcraft_trivariate::constraint_system::Ratio;
    let values = [0, 28, 36, 0];
    let coords = [1, 0, 1, 0];
    let parent = &body.parents[0];
    let bottom = body
        .boundary_regions
        .iter()
        .find(|r| r.lineage.field("role").and_then(Json::text) == Ok("cap_start"))
        .unwrap();
    let a = bottom.region.axis;
    let near = usize::from(bottom.region.upper);
    let band = parent
        .extract_bezier()
        .unwrap()
        .into_iter()
        .find(|c| c.domain[a][near] == parent.domain().unwrap()[a][near])
        .unwrap();
    let [lo, hi] = band.domain[a];
    let middle = Ratio::new(
        lo.numerator() * hi.denominator() + hi.numerator() * lo.denominator(),
        2 * lo.denominator() * hi.denominator(),
    )
    .unwrap();
    for side in 0..4 {
        let entity = format!("stock-edge-{side}");
        let wall_face = body
            .boundary_regions
            .iter()
            .find(|r| {
                r.lineage.field("role").and_then(Json::text) == Ok("lateral")
                    && r.lineage.field("sketch_entity_id").and_then(Json::text)
                        == Ok(entity.as_str())
            })
            .unwrap();
        let direction = wall_face.region.axis;
        let physical = coords[side];
        let end = usize::from(wall_face.region.upper) * band.block.degrees[direction];
        let width = Q::from_integer(values[side].into());
        if side != wall {
            let degrees = band.block.degrees;
            let stride: usize = degrees[direction + 1..].iter().map(|d| d + 1).product();
            for (i, p) in band
                .block
                .controls
                .iter()
                .enumerate()
                .filter(|(i, _)| (i / stride) % (degrees[direction] + 1) == end)
            {
                assert_eq!(
                    i128::from(p[physical]),
                    i128::from(values[side]) * i128::from(p[3]),
                    "wall {side}, control {i} moved off plane"
                );
            }
            continue;
        }
        let mut uvw = [Ratio::new(1, 2).unwrap(); 3];
        uvw[direction] = if wall_face.region.upper {
            Ratio::one()
        } else {
            Ratio::zero()
        };
        uvw[a] = middle;
        let point = parent.evaluate(uvw).unwrap().point;
        let r = Q::new(1.into(), 2.into());
        let d = if values[side] == 0 {
            &point[physical] - width
        } else {
            width - &point[physical]
        };
        let z = &point[2];
        assert!(d > Q::from_integer(0.into()) && d < r);
        if round {
            let x = &r - d;
            let y = &r - z;
            assert_eq!(&x * &x + &y * &y, &r * &r);
        } else {
            assert_eq!(d + z, r);
        }
    }
}

#[test]
fn single_opposite_wall_preserves_three_planes_profile_and_first_band() {
    use solidcraft_trivariate::embedded_edge_edit::HostProjection;
    let sharp = interchange::build(&corpus::polygon(
        "stock",
        &[[0, 0], [28, 0], [28, 36], [0, 36]],
    ))
    .unwrap();
    let (first, _) = apply(&sharp, "cap_end", true, 4);
    let initial = audit_operand(&first).unwrap();
    let published = HostProjection::from_operand(&first).unwrap();
    for wall in 0..4 {
        let selected = one_wall(&first, "cap_start", wall, false, 1);
        let SelectionTarget::Edge {
            mut adjacent_design_faces,
            piece_index,
        } = selected.selection.target
        else {
            unreachable!()
        };
        adjacent_design_faces.sort();
        let key = (adjacent_design_faces, piece_index);
        assert!(
            published
                .edge_targets
                .iter()
                .any(|e| e.as_ref() == Some(&key)),
            "sharp edge not exposed in native selection"
        );
        let mut results = Vec::new();
        for round in [false, true] {
            let req = one_wall(&first, "cap_start", wall, round, 1);
            let EdgeTreatmentOutcome::Accepted { model, report } = treat_edges(req) else {
                panic!("opposite wall {wall}, fillet {round} refused")
            };
            let body = audit_operand(&model).unwrap();
            same_band(&initial, &body, "cap_end");
            check_single_band(&body, wall, round);
            assert_eq!(report.chains.len(), 1);
            let c = &report.chains[0];
            let real = |v: RationalMeasure| v.numerator as f64 / v.denominator as f64;
            let length = [28., 36., 28., 36.][wall];
            let area = if round {
                1. - std::f64::consts::PI / 4.
            } else {
                0.5
            };
            assert!(
                (real(c.signed_volume_change_mm3) + length * 0.25 * area).abs()
                    <= c.signed_volume_error_bound_mm3.map(real).unwrap_or(0.) + 1e-12
            );
            let projection = HostProjection::from_operand(&model).unwrap();
            assert!(
                projection
                    .edge_targets
                    .iter()
                    .filter(|e| e.as_ref() == Some(&key))
                    .count()
                    >= 2,
                "contact selection lost its origin"
            );
            results.push(model);
        }
        let alternate = one_wall(&results[0], "cap_start", wall, true, 1);
        let EdgeTreatmentOutcome::Accepted { model, .. } = treat_edges(alternate) else {
            panic!("replacement refused")
        };
        assert_eq!(model, results[1]);
        for (request, expected) in [
            (
                one_wall(&model, "cap_start", wall, false, 16),
                RefusalCode::SizeExceedsLocalLimit,
            ),
            (
                one_wall(&model, "cap_start", (wall + 1) % 4, false, 1),
                RefusalCode::InteractionWithFeature,
            ),
        ] {
            let EdgeTreatmentOutcome::Refused {
                code,
                previous_model,
                ..
            } = treat_edges(request)
            else {
                panic!("invalid overlap accepted")
            };
            assert_eq!(code, expected);
            assert_eq!(previous_model, model);
        }
    }
}

#[test]
#[ignore = "T3: single-edge treatment following a native cap treatment on 50 stocks"]
fn generated_single_opposite_edges_keep_the_inherited_cap() {
    let mut state = 0x7d8072_u64;
    let mut draw = |bound| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % bound) as i64
    };
    for trial in 0..50 {
        let w = 12 + draw(29u64);
        let h = 14 + draw(37u64);
        let scale = 1 + draw(3u64);
        let recipe = corpus::polygon("stock", &[[0, 0], [w, 0], [w, h], [0, h]]);
        let stock = interchange::build(&corpus::placed(
            recipe,
            trial % 4,
            scale,
            [draw(17u64) - 8, draw(17u64) - 8, draw(17u64) - 8],
        ))
        .unwrap();
        let top = if trial % 3 == 0 {
            "cap_start"
        } else {
            "cap_end"
        };
        let bottom = if top == "cap_start" {
            "cap_end"
        } else {
            "cap_start"
        };
        let wall = trial % 4;
        let (first, _) = apply(&stock, top, trial % 2 == 0, 2 * i128::from(scale));
        let ticks = 1 + i128::from(draw(4u64));
        let round = trial % 3 != 0;
        let EdgeTreatmentOutcome::Accepted { model, report } =
            treat_edges(one_wall(&first, bottom, wall, round, ticks))
        else {
            panic!("generated trial {trial}, wall {wall} refused")
        };
        let (left, right) = (
            audit_operand(&first).unwrap(),
            audit_operand(&model).unwrap(),
        );
        same_band(&left, &right, top);
        assert_eq!(report.chains.len(), 1);
        let r = ticks as f64 / 2.;
        let expected = (if wall % 2 == 0 { w } else { h }) as f64
            * scale as f64
            * r
            * r
            * if round {
                1. - std::f64::consts::PI / 4.
            } else {
                0.5
            };
        let real = |v: RationalMeasure| v.numerator as f64 / v.denominator as f64;
        let c = &report.chains[0];
        assert!(
            (real(c.signed_volume_change_mm3) + expected).abs()
                <= c.signed_volume_error_bound_mm3.map(real).unwrap_or(0.) + 1e-12,
            "trial {trial}"
        );
    }
}
