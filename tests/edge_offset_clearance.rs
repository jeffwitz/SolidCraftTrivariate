use solidcraft_trivariate::edge_ops::{
    curves::RationalBezierSpan, offset_clearance::*, RationalMeasure, RefusalCode,
};
fn line(a: [i128; 2], b: [i128; 2]) -> RationalBezierSpan {
    RationalBezierSpan {
        degree: 1,
        controls: vec![[a[0], a[1], 0, 1], [b[0], b[1], 0, 1]],
    }
}
fn margin(n: i128, d: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: d,
    }
}
#[test]
fn fifty_translated_and_scaled_bands_separate_with_reported_margin() {
    for i in 1..=50 {
        let x = 3 * i;
        let y = -2 * i;
        let a = line([x, y], [x + 10 * i, y]);
        let b = line([x, y + i], [x + 10 * i, y + i]);
        let obstacle = line([x, y + 3 * i], [x + 10 * i, y + 3 * i]);
        let m = margin(i, 2);
        let result =
            certify_band_clearance(&a, &b, &obstacle, m, ClearanceBudget::default()).unwrap();
        assert_eq!(result.requested_clearance_mm, m);
        assert_eq!(result.separated_leaves, 1);
    }
}
#[test]
fn enclosed_feature_cannot_pass_by_testing_only_the_two_rims() {
    let a = line([0, 0], [10, 0]);
    let b = line([0, 4], [10, 4]);
    // This entire obstacle edge lies in the ring, without crossing either rim.
    let obstacle = line([3, 1], [7, 2]);
    let result = certify_band_clearance(
        &a,
        &b,
        &obstacle,
        margin(0, 1),
        ClearanceBudget {
            max_nodes: 100,
            max_depth: 8,
        },
    );
    let error = result.unwrap_err();
    assert_eq!(error.code, RefusalCode::InteractionWithFeature);
    assert!(error.reason.contains("unresolved"));
}
#[test]
fn rational_curve_hull_overlap_can_be_resolved_by_subdivision() {
    let source = RationalBezierSpan {
        degree: 2,
        controls: vec![[0, 0, 0, 1], [5, 8, 0, 1], [10, 0, 0, 1]],
    };
    let offset = RationalBezierSpan {
        degree: 2,
        controls: vec![[0, 1, 0, 1], [5, 9, 0, 1], [10, 1, 0, 1]],
    };
    // Both original hulls overlap in y; actual parabola has maximum y=4.
    let obstacle = line([0, 6], [10, 6]);
    let result = certify_band_clearance(
        &source,
        &offset,
        &obstacle,
        margin(0, 1),
        ClearanceBudget::default(),
    )
    .unwrap();
    assert!(result.visited_nodes > 1);
}
#[test]
fn invalid_input_and_exhausted_budget_are_not_certificates() {
    let a = line([0, 0], [10, 0]);
    let b = line([0, 1], [10, 1]);
    let c = line([0, 5], [10, 5]);
    assert!(certify_band_clearance(&a, &b, &c, margin(0, 0), ClearanceBudget::default()).is_err());
    assert!(certify_band_clearance(
        &a,
        &b,
        &c,
        margin(0, 1),
        ClearanceBudget {
            max_nodes: 0,
            max_depth: 0
        }
    )
    .is_err());
    assert!(certify_band_clearance(&a, &b, &c, margin(4, 1), ClearanceBudget::default()).is_err());
}
