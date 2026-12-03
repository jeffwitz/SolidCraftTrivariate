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
