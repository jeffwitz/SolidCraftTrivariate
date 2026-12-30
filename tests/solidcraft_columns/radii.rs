//! Independent polar check on the encoded controls, including major sweeps.
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::solidcraft_columns::{timeline_recipe, timeline_with_enclosure, Construction},
    tolerance::COLUMN_RELATIVE,
};
use std::f64::consts::TAU;

type P = [f64; 2];

fn raw(a: P, b: P, c: P) -> Json {
    let point = |p: P| format!(r#"{{"pos":[{:.6},{:.6}]}}"#, p[0], p[1]);
    let points = [c, a, b].map(point).join(",");
    parse(&r#"{"script":{"commands":[
        {"command":"timeline.add","params":{"feature":{"id":1,"type":"sketch","name":"section",
            "suppressed":false,"plane":{"type":"origin","name":"XY"},
            "sketch":{"points":[POINTS],"curves":[
            {"type":"arc","construction":false,"id":"wall","a":1,"b":2,"c":0},
            {"type":"line","construction":false,"id":"back","a":2,"b":0},
            {"type":"line","construction":false,"id":"return","a":0,"b":1}],"constraints":[]}}}},
        {"command":"timeline.add","params":{"feature":{"id":2,"type":"extrude","name":"sector",
            "suppressed":false,"extent":{"convention":"total_distance","direction":"positive","distance":"10"},
            "operation":"new_body","profiles":{"type":"all"},"sketch":1}}}
    ]}}"#.replace("POINTS",&points)).unwrap()
}

fn distance(a: P, b: P) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn check_arc(a: P, b: P, c: P) {
    let source = raw(a, b, c);
    let unchanged = source.clone();
    let (recipe, bound) = timeline_with_enclosure(&source).unwrap();
    let bound = bound.unwrap().to_f64().unwrap();
    let radii = [distance(a, c), distance(b, c)];
    let eps = COLUMN_RELATIVE.numerator as f64 / COLUMN_RELATIVE.denominator as f64;
    let budget = radii[0].min(radii[1]) * eps;
    assert!(bound <= budget * (1. + 1e-12));
    assert!(bound > 0.);
    assert_eq!(source, unchanged);
    let (_, advertised) = Construction::plan(&source).unwrap().description();
    let announced = advertised
        .expect("missing radius correction")
        .parse::<num_rational::BigRational>()
        .unwrap()
        .to_f64()
        .unwrap();
    assert!(announced <= budget * (1. + 1e-12));
    let profile = recipe
        .field("outer")
        .unwrap()
        .field("nurbs_entities")
        .unwrap()
        .items()
        .unwrap();
    let curve = &profile[0];
    let net: Vec<[f64; 3]> = curve
        .field("controls")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|q| std::array::from_fn(|i| q.items().unwrap()[i].number().unwrap()))
        .collect();
    let angle = |p: P| (p[1] - c[1]).atan2(p[0] - c[0]);
    let mut last = a;
    let mut turned = 0.;
    for span in net.windows(3).step_by(2) {
        for k in 0..=32 {
            let t = k as f64 / 32.;
            let h: [f64; 3] = std::array::from_fn(|i| {
                span[0][i] * (1. - t).powi(2) + span[1][i] * 2. * t * (1. - t) + span[2][i] * t * t
            });
            assert!(h[2] > 0.);
            let p = [h[0] / h[2], h[1] / h[2]];
            for r in radii {
                assert!((distance(p, c) - r).abs() <= bound.min(announced) + 1e-10);
            }
            if k == 0 {
                assert!(distance(p, last) < 1e-10);
            } else {
                let d = (angle(p) - angle(last)).rem_euclid(TAU);
                assert!(d > 0. && d < TAU / 4.);
                turned += d;
            }
            last = p;
        }
    }
    assert!(distance(last, b) < 1e-10);
    assert!((turned - (angle(b) - angle(a)).rem_euclid(TAU)).abs() < 1e-10);
}

#[test]
fn quantized_arcs_survive_poses_and_rescaling() {
    let mut seed = 0x5EED_A47Cu32;
    let mut random = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        seed as f64 / u32::MAX as f64
    };
    for _ in 0..50 {
        let start = TAU * random();
        let delta = (35. + 240. * random()).to_radians();
        let radius = 24. + 80. * random();
        for (scale, turn, c) in [
            (1., 0., [0., 0.]),
            (0.5, TAU / 4., [-8., 11.]),
            (3., 0.31, [16., -31.]),
        ] {
            let ray = |theta: f64, offset: f64| {
                let r = (radius + offset) * scale;
                let (s, k) = (theta + turn).sin_cos();
                [c[0] + r * k, c[1] + r * s].map(|v| (v * 1e6).round() / 1e6)
            };
            check_arc(ray(start, 0.), ray(start + delta, 5e-6), c);
        }
    }
}

#[test]
fn exact_and_near_miss_preserve_the_source() {
    let src = |a, b| raw(a, b, [0.; 2]);
    for y in [10., -10.] {
        let input = src([10., 0.], [0., y]);
        let (translated, bound) = timeline_with_enclosure(&input).unwrap();
        assert_eq!(translated, timeline_recipe(&input).unwrap());
        assert_eq!(bound, None);
        assert!(Construction::plan(&input)
            .unwrap()
            .description()
            .1
            .is_none());
    }
    for bad in [[0., 10.000011], [0., 0.], [10., 0.], [10.000001, 0.]] {
        let input = src([10., 0.], bad);
        let before = input.clone();
        assert!(timeline_with_enclosure(&input).is_err());
        assert_eq!(input, before);
    }
    // A very small chord traversed the long way puts the projected
    // centre too far off for a full turn. Endpoint radii alone pass.
    let gap = src([10., 0.], [10.000001, -0.001]);
    let unchanged = gap.clone();
    assert!(timeline_with_enclosure(&gap)
        .unwrap_err()
        .contains("full sweep"));
    assert_eq!(gap, unchanged);
    check_arc([10., 0.], [0., 10.000010], [0.; 2]);
    check_arc([10., 0.], [0., 10.000009], [0.; 2]);
    check_arc([10., 0.], [-10.000001, 0.], [0.; 2]);
}

/// An actual reopened timeline with rounded endpoints and shallow
/// tangent mismatches. Keep every source point, verify both routes
/// report the deviation and exercise the full chart and STEP gates.
#[test]
fn rounded_junctions_reach_the_placed_body() {
    use solidcraft_trivariate::section_patches::columns::placed_cells_wide;
    let input = parse(include_str!(
        "../regressions/timeline_columns/rotated.export.json"
    ))
    .unwrap();
    let snapshot = input.clone();
    let plan = Construction::plan(&input).unwrap();
    let reported = plan.description().1.expect("no source bound");
    let (columns, contacts) = placed_cells_wide(&input, None).unwrap();
    assert!(contacts.is_empty());
    assert_eq!(columns.profile_bound_mm.unwrap().to_string(), reported);
    let placed = plan.place().unwrap().body;
    assert!(!placed.interfaces.is_empty());
    placed.validate_structure().unwrap();
    placed.validate_interface_orientation().unwrap();
    assert_eq!(placed.to_json(), columns.body.to_json());
    assert_eq!(
        placed
            .export_step_wide()
            .unwrap()
            .matches("MANIFOLD_SOLID_BREP(")
            .count(),
        1
    );
    assert!(
        placed_cells_wide(&input, Some(&parse("0.000000001").unwrap()))
            .err()
            .unwrap()
            .contains("exceeds absolute cap")
    );
    assert!(timeline_recipe(&input).is_err());
    assert_eq!(snapshot, input);
}
