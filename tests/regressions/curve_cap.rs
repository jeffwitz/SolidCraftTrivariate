//! Native counterparts of the SolidCraft sketch sweep.
use super::{body_volume, moved};
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::Json,
    section_patches::{
        section_recipe_from_spans, sketch_arc_spans, sketch_quarter_arc, NativeFeature,
    },
};
use std::f64::consts::PI;

fn line(a: [f64; 2], b: [f64; 2]) -> Vec<[f64; 3]> {
    [a, b].map(|[x, y]| [x, y, 1.]).to_vec()
}
fn recipe(spans: Vec<Vec<[f64; 3]>>, ids: &[&str], height: f64) -> Json {
    section_recipe_from_spans(
        &spans,
        &ids.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        height,
        "plate",
    )
    .unwrap()
}
fn sector(r: f64, h: f64) -> Json {
    recipe(
        vec![
            line([0., r], [0., 0.]),
            line([0., 0.], [r, 0.]),
            sketch_quarter_arc([0., 0.], [r, 0.], [0., r]).unwrap(),
        ],
        &["side", "base", "arc"],
        h,
    )
}
fn wave(r: f64, h: f64, arch: bool) -> Json {
    let y = if arch { r } else { r + 4. };
    let d = if arch { 5. } else { 0. };
    recipe(
        vec![
            line([0., r], [0., 0.]),
            line([0., 0.], [30., 0.]),
            line([30., 0.], [30., y]),
            vec![
                [30., y, 1.],
                [20., y + d, 1.],
                [10., r + d, 1.],
                [0., r, 1.],
            ],
        ],
        &["left", "base", "right", "wave"],
        h,
    )
}
fn op(round: bool, scale: i64) -> EdgeOperation {
    let a = RationalMeasure {
        numerator: scale.into(),
        denominator: 2,
    };
    if round {
        EdgeOperation::Fillet { radius_mm: a }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: a,
        }
    }
}

fn rounded(h: f64) -> Json {
    recipe(
        vec![
            line([0., 0.], [30., 0.]),
            line([30., 0.], [30., 15.]),
            sketch_quarter_arc([25., 15.], [30., 15.], [25., 20.]).unwrap(),
            line([25., 20.], [0., 20.]),
            line([0., 20.], [0., 0.]),
        ],
        &["l1", "l2", "a1", "l3", "l4"],
        h,
    )
}
fn half(r: f64, h: f64, single: bool) -> Json {
    let mut spans = vec![line([-r, 0.], [r, 0.])];
    spans.extend(sketch_arc_spans([0., 0.], [r, 0.], [-r, 0.]).unwrap());
    recipe(
        spans,
        if single {
            &["dia", "arc", "arc"]
        } else {
            &["dia", "a", "b"]
        },
        h,
    )
}

// For a swept parallel curve the removed section is L d - turn d²/2.
// Integrate d and d² analytically over the circular or linear axial law.
fn verify(
    f: &mut NativeFeature,
    ids: Vec<String>,
    upper: bool,
    round: bool,
    k: i64,
    geom: [f64; 3],
    fitted: bool,
) {
    let [base, length, turn] = geom;
    f.continue_cap("plate-outline", upper, op(round, k), ids.clone())
        .unwrap();
    let mut observed = std::collections::BTreeSet::new();
    for r in &f.body().boundary_regions {
        if matches!(
            r.lineage.field("role").and_then(Json::text),
            Ok("cap_chamfer" | "cap_fillet")
        ) {
            observed.insert(
                r.lineage
                    .field("sketch_entity_id")
                    .unwrap()
                    .text()
                    .unwrap()
                    .to_string(),
            );
        }
    }
    assert_eq!(observed, ids.into_iter().collect());
    f.body().validate_interface_orientation().unwrap();
    f.body().certified_spans(200_000).unwrap();
    assert_eq!(
        NativeFeature::from_json(&f.to_json())
            .unwrap()
            .definition_body()
            .unwrap(),
        *f.body()
    );
    let (a, b) = if round {
        (1. - PI / 4., 5. / 3. - PI / 2.)
    } else {
        (0.5, 1. / 3.)
    };
    let expected = (base - length * a / 4. + turn * b / 16.) * (k as f64).powi(3);
    let measured = body_volume(f.body());
    let tol = if fitted {
        0.001 * length * 0.5 * (k as f64).powi(2)
    } else {
        0.00005 * (k as f64).powi(3)
    };
    assert!(
        (expected - measured).abs() < tol,
        "{expected} vs {measured}"
    );
}

fn cases(i: usize, seed: u64) {
    let r = (12 + seed % 17) as f64;
    let k = 1 + ((seed >> 8) % 3) as i64;
    let t = [(seed % 23) as i64 - 10, ((seed >> 16) % 33) as i64 - 16];
    let h = 10. * k as f64;
    let (j, click, chain, expected, geom) = match i % 5 {
        0 => (
            sector(r, h),
            "arc",
            false,
            vec!["arc"],
            [PI * r * r * 2.5, PI * r / 2., PI / 2.],
        ),
        1 => (
            half(r, h, true),
            "arc#1",
            false,
            vec!["arc#1", "arc#2"],
            [PI * r * r * 5., PI * r, PI],
        ),
        2 => (
            half(r, h, false),
            "b",
            true,
            vec!["a", "b"],
            [PI * r * r * 5., PI * r, PI],
        ),
        3 => (
            rounded(h),
            "a1",
            true,
            vec!["a1", "l2", "l3"],
            [(575. + 25. * PI / 4.) * 10., 40. + 5. * PI / 2., PI / 2.],
        ),
        _ => {
            // Integral of speed. The endpoint tangents agree, so turn is zero.
            let length = (0..4096)
                .map(|j| {
                    let u = (j as f64 + 0.5) / 4096.;
                    30_f64.hypot(24. * u * (1. - u))
                })
                .sum::<f64>()
                / 4096.;
            (
                wave(r, h, false),
                "wave",
                false,
                vec!["wave"],
                [300. * (r + 2.), length, 0.],
            )
        }
    };
    let mut f = NativeFeature::new("plate".into(), moved(&j, (i / 5) as u8, k, t)).unwrap();
    let upper = i / 10 % 2 == 0;
    let ids = f
        .cap_chain("plate-outline", upper, &[click.to_string()], chain)
        .unwrap();
    assert_eq!(ids, expected);
    verify(&mut f, ids, upper, i / 5 % 2 == 0, k, geom, i % 5 == 4);
}

#[test]
fn picked_curves() {
    for i in 0..10 {
        cases(i, 8);
    }
}
#[test]
#[ignore = "seeded curved edges and exact replay"]
fn generated_curves() {
    let mut seed = 0x5ef7_c006_u64;
    for i in 0..60 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        cases(i, seed);
    }
}
#[test]
fn rejected_ends_are_atomic() {
    for (j, id, reason) in [
        (half(15., 10., false), "a", "partial_cap_tangent_stop"),
        (rounded(10.), "a1", "partial_cap_tangent_stop"),
        (
            wave(20., 10., true),
            "wave",
            "partial_cap_graph_offset_unproven",
        ),
    ] {
        let mut f = NativeFeature::new("plate".into(), j).unwrap();
        let before = f.to_json();
        for round in [true, false] {
            let ids = f
                .cap_chain("plate-outline", true, &[id.into()], false)
                .unwrap();
            assert_eq!(ids, [id]);
            assert_eq!(
                f.continue_cap("plate-outline", true, op(round, 2), ids)
                    .err(),
                Some(reason)
            );
            assert_eq!(f.to_json(), before);
        }
    }
    for p in [[0., 0.], [1., 0.], [1., 1.], [0., 1.001]] {
        assert!(sketch_arc_spans([0., 0.], [1., 0.], p).is_err());
    }
    assert_eq!(
        sketch_arc_spans([1., 2.], [3., 2.], [1., 0.])
            .unwrap()
            .len(),
        3
    );
}
fn bend(r: f64, h: f64) -> Json {
    let arc = |a, b| sketch_quarter_arc([0., 0.], a, b).unwrap();
    let mut inner = arc([r, 0.], [0., r]);
    inner.reverse();
    let b = r + 10.;
    recipe(
        vec![
            line([r, 0.], [b, 0.]),
            arc([b, 0.], [0., b]),
            line([0., b], [0., r]),
            inner,
        ],
        &["l1", "outer", "l2", "inner"],
        h,
    )
}
#[test]
fn inner_and_outer_bend() {
    for k in 1..=4 {
        let r = 8. + k as f64;
        for (id, radius, sign) in [("inner", r, -1.), ("outer", r + 10., 1.)] {
            for round in [true, false] {
                let j = bend(r, 10. * k as f64);
                let mut f =
                    NativeFeature::new("plate".into(), moved(&j, k as u8, k, [3, -5])).unwrap();
                let ids = f
                    .cap_chain("plate-outline", true, &[id.into()], true)
                    .unwrap();
                assert_eq!(ids, [id]);
                verify(
                    &mut f,
                    ids,
                    true,
                    round,
                    k,
                    [
                        PI * (20. * r + 100.) * 2.5,
                        PI * radius / 2.,
                        sign * PI / 2.,
                    ],
                    false,
                );
            }
        }
    }
}
#[test]
fn arch_parallel_stops() {
    // The true normal offset of the parabola trimmed against its walls
    // is checked independently in the host sweep. Exercise variations
    // of the frame, curvature, stop positions and axial law here.
    for i in 0..8 {
        let k = 1 + i % 2;
        let j = wave(17. + i as f64, 10. * k as f64, true);
        let mut f =
            NativeFeature::new("plate".into(), moved(&j, (i / 2) as u8, k, [7, -3])).unwrap();
        let before = body_volume(f.body());
        f.continue_cap(
            "plate-outline",
            i % 3 != 0,
            op(i % 3 == 0, 1),
            vec!["wave".into()],
        )
        .unwrap();
        let mut count = 0;
        for r in &f.body().boundary_regions {
            if matches!(
                r.lineage.field("role").and_then(Json::text),
                Ok("cap_chamfer" | "cap_fillet")
            ) {
                assert_eq!(
                    r.lineage.field("sketch_entity_id").unwrap().text().unwrap(),
                    "wave"
                );
                assert_eq!(
                    r.metadata
                        .field("offset_approximation")
                        .unwrap()
                        .field("method")
                        .unwrap()
                        .text()
                        .unwrap(),
                    "certified_graph_offset"
                );
                count += 1;
            }
        }
        assert!(count > 0);
        f.body().validate_interface_orientation().unwrap();
        f.body().certified_spans(200000).unwrap();
        assert_eq!(
            NativeFeature::from_json(&f.to_json())
                .unwrap()
                .definition_body()
                .unwrap(),
            *f.body()
        );
        let delta = before - body_volume(f.body());
        let area = 0.25 * if i % 3 == 0 { 1. - PI / 4. } else { 0.5 };
        // Every offset strip is at least as wide as the normal
        // distance, at most sqrt(1 + max_slope²) times as wide.
        let min = 30. * k as f64 * area;
        assert!(delta > min && delta < min * 1.12, "{delta} vs {min}");
    }
}
