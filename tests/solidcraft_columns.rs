#[path = "references/stations/mod.rs"]
mod data;
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::{
        columns::layered_section,
        solidcraft_columns::{decimal_recipe, timeline_recipe},
    },
};
use std::f64::consts::PI;
const BOX: &str = include_str!("regressions/timeline_columns/real.export.json");
const SKETCH: &str = include_str!("regressions/timeline_columns/sketch.export.json");
const JOIN: &str = include_str!("regressions/timeline_columns/join.export.json");
fn volume(input: &Json) -> f64 {
    let b = layered_section(input).unwrap();
    data::oracle::checked_moments(&b.body, true, |_| true).unwrap()[0]
}
#[test]
fn actual_exports() {
    for (input, expected) in [
        (BOX, (80.25 * 46.45 - PI * 4.05 * 4.05) * 12.7),
        (JOIN, (80.25 * 46.45 + PI * 4.05 * 4.05) * 12.7),
        (SKETCH, 80. * 50. * 12.7 - PI * 3.2 * 3.2 * 6.35),
    ] {
        let r = timeline_recipe(&parse(input).unwrap()).unwrap();
        let v = volume(&r);
        assert!((v - expected).abs() < 1e-8 * expected, "{v} vs {expected}");
    }
}
#[test]
fn decimal_xy_and_homogeneous_controls() {
    let plain = parse(include_str!(
        "regressions/timeline_columns/10_decimal_dimensions_plain.json"
    ))
    .unwrap();
    let encoded = parse(include_str!(
        "regressions/timeline_columns/10_decimal_dimensions_by_weights.json"
    ))
    .unwrap();
    assert!(layered_section(&plain).is_err());
    let r = decimal_recipe(&plain).unwrap();
    assert_eq!(r, decimal_recipe(&r).unwrap());
    assert!((volume(&r) - volume(&encoded)).abs() < 1e-7);
}
#[test]
fn all_unsupported_steps_without_partial_recipe() {
    let bad = BOX
        .replace("\"box\"", "\"fillet\"")
        .replace("\"cylinder\"", "\"chamfer\"")
        .replace("\"omitted\":[]", "\"omitted\":[\"part\"]");
    let r = parse(&bad).unwrap();
    let saved = r.clone();
    let e = timeline_recipe(&r).unwrap_err();
    for label in ["part", "fillet", "chamfer", "step 1", "step 2"] {
        assert!(e.contains(label), "{e}")
    }
    assert_eq!(r, saved);
    for input in [
        BOX.replace("4.05", "R / 2"),
        BOX.replace("4.05", "0.0000001"),
        BOX.replace("\"cut\"", "\"new_body\""),
        BOX.replace("[0.0,0.0,1.0]", "[1,0,0]"),
        SKETCH.replace("\"XY\"", "\"XZ\""),
        SKETCH.replace("\"all\"", "\"selected\""),
        SKETCH.replace("\"circle\"", "\"spline\""),
    ] {
        assert!(timeline_recipe(&parse(&input).unwrap()).is_err(), "{input}");
    }
}
#[test]
fn seeded_translated_rotated_scaled_exports() {
    let mut state = 93271_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i32 % 57
    };
    for i in 0..50 {
        let (x, y, s) = (next() as f64, next() as f64, 1. + (i % 3) as f64);
        let (w, b, u, v) = if i % 2 == 0 {
            (80.25, 46.45, 12.6, 20.4)
        } else {
            (46.45, 80.25, 26.05, 12.6)
        };
        let source = BOX
            .replace("[1.1,2.2,0.0]", &format!("[{x},{y},0]"))
            .replace(
                "[13.7,22.6,0.0]",
                &format!("[{:.2},{:.2},0]", x + u * s, y + v * s),
            )
            .replace("80.25", "LENGTH")
            .replace("46.45", &format!("{:.2}", b * s))
            .replace("LENGTH", &format!("{:.2}", w * s))
            .replace("\"12.7\"", &format!("\"{:.2}\"", 12.7 * s))
            .replace("\"4.05\"", &format!("\"{:.2}\"", 4.05 * s));
        let recipe = timeline_recipe(&parse(&source).unwrap()).unwrap();
        let expected = (w * b - PI * 4.05 * 4.05) * 12.7 * s.powi(3);
        assert!((volume(&recipe) - expected).abs() < 1e-8 * expected);
    }
}

#[path = "solidcraft_columns/radii.rs"]
mod radii;

#[path = "solidcraft_columns/tangencies.rs"]
mod tangencies;

#[path = "solidcraft_columns/contact_spans.rs"]
mod contact_spans;
