#[path = "references/stations/mod.rs"]
mod data;
use data::{circle, oracle::checked_moments, rect, sketch};
use solidcraft_trivariate::{json, section_patches::columns::layered_section};
use std::f64::consts::PI;
fn high(op: String, z: i64) -> String {
    op.replace("\"z_interval_mm\":[0,", &format!("\"z_interval_mm\":[{z},"))
}
#[test]
fn seeded_material() {
    let mut state = 761985_u64;
    let mut next = |m| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64 % m
    };
    for i in 0..50 {
        let (x, y, s, r) = (next(79) - 40, next(87) - 40, 1 + next(3), 3 + next(4));
        let point = |u, v| {
            if i % 2 == 0 {
                [x + s * u, y + s * v]
            } else {
                [x - s * v, y + s * u]
            }
        };
        let box_at = |id: &str, u, v, w, h, z| {
            let [a, b] = point(u, v);
            let (w, h) = if i % 2 == 0 { (w, h) } else { (h, w) };
            rect(id, a, b, s * w, s * h, z)
        };
        let stock = box_at("stock", 40, 30, 40, 30, None);
        let local = |[a, b, z]: [f64; 3]| {
            let (a, b, c) = (
                (a - x as f64) / s as f64,
                (b - y as f64) / s as f64,
                z / s as f64,
            );
            if i % 2 == 0 {
                [a, b, c]
            } else {
                [b, -a, c]
            }
        };

        let u = 44 + next(4);
        let floor = 3 + next(4);
        let cut = high(box_at("deep", u - 15, 30, 15, 15, Some(12 * s)), floor * s);
        let tool = high(circle("round", point(u, 30), r * s, 12 * s), 8 * s);
        let j = sketch(&stock, &[cut, tool], 12 * s);
        let b = layered_section(&j).unwrap();
        let v = checked_moments(&b.body, true, |p| {
            let [a, b, z] = local(p);
            let d = a - u as f64;
            (z < floor as f64 || d < -30. || d > 0. || (b - 30.).abs() > 15.)
                && (z < 8. || d.hypot(b - 30.) > r as f64)
        })
        .unwrap()[0];
        let expected = ((80 * 60 * 12 - 900 * (12 - floor)) as f64 - 2. * PI * (r * r) as f64)
            * (s * s * s) as f64;
        assert!((v / expected - 1.).abs() < 1e-8, "{i}: {v} {expected}");
    }
}
#[test]
fn public_round_pocket() {
    let j = json::parse(include_str!(
        "regressions/external_overlay/4_round_pocket_on_pocket_side.json"
    ))
    .unwrap();
    let b = layered_section(&j).unwrap();
    let v = checked_moments(&b.body, true, |_| true).unwrap()[0];
    assert!((v - (51300. - 50. * PI)).abs() < 1e-6);
}
#[test]
fn touching_without_crossing() {
    let j = sketch(
        &rect("stock", 0, 0, 40, 30, None),
        &[
            high(rect("deep", -15, 0, 15, 15, Some(12)), 5),
            high(circle("round", [5, 0], 5, 12), 8),
        ],
        12,
    );
    let before = j.to_string();
    assert!(layered_section(&j).is_err());
    assert_eq!(j.to_string(), before);
}
