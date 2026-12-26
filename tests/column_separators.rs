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

        let floor = 6 + next(3);
        let cut = high(box_at("step", 66, 30, 16, 32, Some(12 * s)), floor * s);
        let tool = circle("cross", point(50, 30), r * s, 12 * s);
        let d = 3 + next(3);
        let a = 14 + next(3);
        let remote = circle("bore", point(a, 15), d * s, 12 * s);
        let j = sketch(&stock, &[cut, tool, remote], 12 * s);
        let b = layered_section(&j).unwrap_or_else(|e| panic!("{i}: {e}"));
        let v = checked_moments(&b.body, true, |p| {
            let [u, v, z] = local(p);
            (z < floor as f64 || u < 50.)
                && (u - 50.).hypot(v - 30.) > r as f64
                && (u - a as f64).hypot(v - 15.) > d as f64
        })
        .unwrap()[0];
        let expected = (((50 * 12 + 30 * floor) * 60) as f64
            - PI * ((12 + floor) * r * r + 24 * d * d) as f64 / 2.)
            * (s * s * s) as f64;
        assert!((v / expected - 1.).abs() < 1e-8, "{i}: {v} {expected}");
    }
}
#[test]
fn public_step() {
    for (text, extra) in [
        (
            include_str!("regressions/external_overlay/3_hole_across_step.json"),
            0.,
        ),
        (
            include_str!("regressions/external_overlay/3_hole_across_step_plus_bore.json"),
            12.,
        ),
    ] {
        let j = json::parse(text).unwrap();
        let b = layered_section(&j).unwrap();
        let v = checked_moments(&b.body, true, |_| true).unwrap()[0];
        assert!((v - (48600. - 25. * PI * (9.5 + extra))).abs() < 1e-6);
    }
}
#[test]
fn tangent_holes() {
    let j = sketch(
        &rect("stock", 40, 30, 40, 30, None),
        &[
            high(rect("step", 66, 30, 16, 32, Some(12)), 7),
            circle("cross", [50, 30], 5, 12),
            circle("touch", [40, 30], 5, 12),
        ],
        12,
    );
    let before = j.to_string();
    assert!(layered_section(&j).is_err());
    assert_eq!(j.to_string(), before);
}
