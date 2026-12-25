#[path = "references/stations/mod.rs"]
mod data;
use data::{circle, oracle::checked_moments, sketch};
use solidcraft_trivariate::{json, section_patches::columns::layered_section};
use std::f64::consts::PI;

fn blank(c: [i64; 2], r: i64) -> String {
    let mut plate = json::parse(&circle("stock", c, r, 1)).unwrap();
    if let json::Json::Object(o) = &mut plate {
        for key in ["operation_id", "operation", "z_interval_mm"] {
            o.remove(key);
        }
    }
    plate.to_string()
}
#[test]
fn public_discs() {
    for (input, r) in [
        (
            include_str!("regressions/mixed_columns/6_disc_two_bores_a.json"),
            30,
        ),
        (
            include_str!("regressions/mixed_columns/6_disc_two_bores_b.json"),
            30,
        ),
        (
            include_str!("regressions/mixed_columns/6_disc_two_bores_c.json"),
            35,
        ),
        (
            include_str!("regressions/mixed_columns/6_disc_two_bores_d.json"),
            35,
        ),
    ] {
        let j = json::parse(input).unwrap();
        let b = layered_section(&j).unwrap();
        let v = checked_moments(&b.body, true, |_| true).unwrap()[0];
        assert!((v / (12. * PI * (r * r - 16 - 25) as f64) - 1.).abs() < 1e-8);
    }
}
#[test]
fn generated() {
    let mut state = 844577_u64;
    let mut next = |m| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64 % m
    };
    let mut failures = vec![];
    for i in 0..50 {
        let (x, y, s, r, h) = (
            next(117) - 50,
            next(105) - 64,
            1 + next(2),
            30 + next(6),
            10 + next(4),
        );
        let (a, b) = (3 + next(3), 4 + next(2));
        let point = |u, v| {
            if i % 2 == 0 {
                [x + u * s, y + v * s]
            } else {
                [x - v * s, y + u * s]
            }
        };
        let left = point(-8 - next(6), next(15) - 7);
        let right = point(8 + next(5), next(13) - 6);
        let stock = blank([x, y], s * r);
        let j = sketch(
            &stock,
            &[
                circle("left", left, a * s, h * s),
                circle("right", right, b * s, h * s),
            ],
            h * s,
        );
        let body = match layered_section(&j) {
            Ok(c) => c,
            Err(e) => {
                failures.push((i, e));
                continue;
            }
        };
        let v = checked_moments(&body.body, true, |[u, v, _]| {
            let d = |[i, j]: [i64; 2]| (u - i as f64).hypot(v - j as f64);
            d([x, y]) < (s * r) as f64 && d(left) > (a * s) as f64 && d(right) > (b * s) as f64
        })
        .unwrap()[0];
        let expect = PI * ((r * r - a * a - b * b) * s * s * s * h) as f64;
        assert!((v / expect - 1.).abs() < 1e-8);
    }
    assert!(failures.is_empty(), "{failures:?}");
}
#[test]
fn contacts_refuse() {
    for p in [[26, 0], [1, 0]] {
        let j = sketch(
            &blank([0, 0], 30),
            &[circle("left", [-8, 0], 5, 12), circle("right", p, 4, 12)],
            12,
        );
        let before = j.to_string();
        assert!(layered_section(&j).is_err());
        assert_eq!(before, j.to_string());
    }
}
