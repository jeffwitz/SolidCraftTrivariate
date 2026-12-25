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
        let (x, y, s, r) = (next(79) - 40, next(87) - 40, 1 + next(3), 3 + next(3));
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

        let (u, floor, d) = (24 + next(4), 5 + next(3), r + 3);
        let notch = high(box_at("open", 73, 30, 9, 10, Some(12 * s)), 5 * s);
        let pilot = circle("pilot", point(u, 30), r * s, 12 * s);
        let recess = high(circle("seat", point(u, 30), d * s, 12 * s), floor * s);
        let j = sketch(&stock, &[notch, pilot, recess], 12 * s);
        let answer = layered_section(&j).unwrap_or_else(|e| panic!("{i}: {e}"));
        let v = checked_moments(&answer.body, true, |p| {
            let [a, b, z] = local(p);
            let radius = if z > floor as f64 { d } else { r };
            (z < 5. || a < 64. || (b - 30.).abs() > 10.)
                && (a - u as f64).hypot(b - 30.) > radius as f64
        })
        .unwrap()[0];
        let expected = ((80 * 60 * 12 - 16 * 20 * 7) as f64
            - PI * (r * r * floor + d * d * (12 - floor)) as f64)
            * (s * s * s) as f64;
        assert!((v / expected - 1.).abs() < 1e-8, "{i}: {v} {expected}");
    }
}
#[test]
fn public_combination() {
    let slot = 15. * 20. * 7.;
    let seat = PI * (16. + 49.) * 6.;
    for (text, removed) in [
        (
            include_str!("regressions/mixed_columns/5_counterbore_alone.json"),
            seat,
        ),
        (
            include_str!("regressions/mixed_columns/5_side_notch_alone.json"),
            slot,
        ),
        (
            include_str!("regressions/mixed_columns/5_side_notch_plus_counterbore.json"),
            slot + seat,
        ),
    ] {
        let j = json::parse(text).unwrap();
        let b = layered_section(&j).unwrap();
        let v = checked_moments(&b.body, true, |_| true).unwrap()[0];
        assert!((v - (57600. - removed)).abs() < 1e-6);
    }
}
#[test]
fn touching_or_crossing_curves_are_not_separated() {
    for delta in [3, 5, 11] {
        let j = sketch(
            &rect("stock", 40, 30, 40, 30, None),
            &[
                high(rect("open", 73, 30, 9, 10, Some(12)), 5),
                circle("pilot", [25, 30], 4, 12),
                high(circle("seat", [25 + delta, 30], 7, 12), 6),
            ],
            12,
        );
        let before = j.to_string();
        assert!(layered_section(&j).is_err());
        assert_eq!(before, j.to_string());
    }
}
