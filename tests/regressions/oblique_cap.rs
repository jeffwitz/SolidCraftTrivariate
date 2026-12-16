//! Single-edge SolidCraft regressions. Independent section-area volume oracle.
use super::{body_volume, moved};
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    json::{parse, Json},
    section_patches::NativeFeature,
};

fn profile(inner: bool, width: i64, run: i64, rise: i64, h: i64) -> Json {
    let v = [[0, 0], [width, 0], [width - run, rise], [0, rise]];
    let sides = format!(r#""vertices":{v:?},"entity_ids":["a","b","c","d"]"#);
    let (outer, ops) = if inner {
        let stock = [
            [-8, -8],
            [width + 8, -8],
            [width + 8, rise + 8],
            [-8, rise + 8],
        ];
        (
            format!(r#""vertices":{stock:?},"entity_ids":["i","j","k","l"]"#),
            format!(
                r#"{{"id":"window","operation":"remove","operation_id":"cut","z_interval_mm":[0,{h}],{sides}}}"#
            ),
        )
    } else {
        (sides, String::new())
    };
    parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"plate","outer":{{"id":"rim",{outer}}},"operations":[{ops}],"height_mm":{h}}}"#)).unwrap()
}

fn treatment(round: bool, scale: i64) -> EdgeOperation {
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

#[test]
fn single_edge_t2() {
    for (inner, run, round, edge) in [
        (false, 15, true, "b"),
        (false, 15, false, "a"),
        (false, 11, true, "b"),
        (false, 11, false, "c"),
        (true, 0, true, "b"),
        (true, 15, false, "a"),
    ] {
        check(inner, 32, run, 20, 1, 0, round, edge, true);
    }
}

fn check(
    inner: bool,
    width: i64,
    run: i64,
    rise: i64,
    scale: i64,
    turn: u8,
    round: bool,
    edge: &str,
    upper: bool,
) {
    let base = profile(inner, width, run, rise, 10 * scale);
    let input = moved(&base, turn, scale, [13 * turn as i64, -7 * turn as i64]);
    let mut f = NativeFeature::new("plate".into(), input).unwrap();
    let contour = if inner { "window" } else { "rim" };
    f.continue_cap(contour, upper, treatment(round, scale), vec![edge.into()])
        .unwrap_or_else(|e| {
            panic!("{inner} {width} {run} {rise} {scale} {turn} {round} {edge} {upper}: {e}")
        });
    f.body().validate_interface_orientation().unwrap();
    f.body().certified_spans(200_000).unwrap();
    let restored = NativeFeature::from_json(&f.to_json()).unwrap();
    assert_eq!(restored.definition_body().unwrap(), *f.body());
    let mut seen = 0;
    for face in &f.body().boundary_regions {
        if matches!(
            face.lineage.field("role").unwrap().text().unwrap(),
            "cap_chamfer" | "cap_fillet"
        ) {
            seen += 1;
            assert_eq!(
                face.lineage
                    .field("sketch_entity_id")
                    .unwrap()
                    .text()
                    .unwrap(),
                edge
            );
            assert_eq!(
                face.metadata.field("offset_approximation").is_ok(),
                edge == "b" && run == 11
            );
        }
    }
    assert!(seen > 0);
    let (w, x, y, s) = (width as f64, run as f64, rise as f64, scale as f64);
    let (length, slope) = match edge {
        "a" => (w, -x / y),
        "b" => (x.hypot(y), 0.),
        "c" => (w - x, x / y),
        _ => (y, 0.),
    };
    let area = (w - x / 2.) * y;
    let stock = if inner {
        (w + 16.) * (y + 16.) - area
    } else {
        area
    };
    let pi = std::f64::consts::PI;
    let (i1, i2) = if round {
        (1. - pi / 4., 5. / 3. - pi / 2.)
    } else {
        (0.5, 1. / 3.)
    };
    let loss = length * i1 / 4. + (if inner { -slope } else { slope }) * i2 / 16.;
    let expected = (stock * 10. - loss) * s.powi(3);
    let actual = body_volume(f.body());
    let tol = if edge == "b" && run == 11 {
        0.001 * length * s * s
    } else {
        2e-7 * expected
    };
    assert!((actual - expected).abs() < tol, "{actual} vs {expected}");
}

#[test]
#[ignore = "T3: generated oblique outer and through rims"]
fn varied_single_edges() {
    let mut seed = 0x051e_2a26_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        seed >> 32
    };
    for case in 0..56 {
        let w = 34 + (next() % 16) as i64;
        let (run, rise) = [
            (15, 20),
            (11, 20),
            (6, 8),
            (9, 12),
            (8, 15),
            (12, 16),
            (5, 12),
        ][case % 7];
        let inner = case % 2 == 1;
        let turn = (next() % 4) as u8;
        let scale = 1 + (next() % 3) as i64;
        let edge = ["a", "b", "c", "d"][(case / 2) % 4];
        check(
            inner,
            w,
            run,
            rise,
            scale,
            turn,
            (case / 8) % 2 == 0,
            edge,
            case % 3 == 0,
        );
    }
}

#[test]
fn unsafe_endpoints_preserve_the_revision() {
    let mut f = NativeFeature::new("plate".into(), profile(false, 16, 15, 20, 10)).unwrap();
    let original = f.to_json();
    // The top edge only has 1 mm to slide along the sloping wall.
    let collision = f.continue_cap("rim", true, treatment(false, 4), vec!["b".into()]);
    assert_eq!(collision.err().unwrap(), "partial_cap_endpoint_collision");
    assert_eq!(original, f.to_json());
    assert!(f
        .continue_cap("rim", true, treatment(true, 1), vec!["absent".into()])
        .is_err());
    assert_eq!(original, f.to_json());
}

#[test]
fn adjacent_edges_share_one_miter_after_replay() {
    for run in [11, 15] {
        let input = profile(false, 32, run, 20, 10);
        let mut f = NativeFeature::new("plate".into(), input).unwrap();
        let op = treatment(true, 1);
        for id in ["a", "b"] {
            f.continue_cap("rim", true, op, vec![id.into()]).unwrap();
            f = NativeFeature::from_json(&f.to_json()).unwrap();
            assert_eq!(f.body(), &f.definition_body().unwrap());
        }
        f.body().certified_spans(200_000).unwrap();
        // Slice the trapezoid at offset d from the bottom and sloping
        // sides. The height remaining is 20-d, the sloping line recedes
        // by d*hypot(run,20)/20 at any given height.
        let x = run as f64;
        let l = x.hypot(20.);
        let pi = std::f64::consts::PI;
        let loss = (32. + l) * (1. - pi / 4.) / 4. - (x / 2. + l) / 20. * (5. / 3. - pi / 2.) / 8.;
        let expected = (32. - x / 2.) * 200. - loss;
        let volume = body_volume(f.body());
        let tolerance = if run == 15 { 1e-4 } else { 0.001 * l };
        assert!(
            (volume - expected).abs() < tolerance,
            "{volume} vs {expected}"
        );
        if run == 11 {
            let old = f.to_json();
            assert_eq!(
                f.continue_cap("rim", true, treatment(false, 1), vec!["d".into()])
                    .err(),
                Some("partial_cap_bounded_mixed_profiles")
            );
            assert_eq!(old, f.to_json());
        }
    }
}
