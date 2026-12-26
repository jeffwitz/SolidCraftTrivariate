#[path = "references/stations/mod.rs"]
mod data;
use data::{circle, oracle::checked_moments, rect, sketch};
use solidcraft_trivariate::section_patches::columns::layered_section;
use std::f64::consts::PI;

#[test]
fn diagonal_cavities() {
    let mut state = 733017_u64;
    let mut next = |m| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64 % m
    };
    let mut errors = vec![];
    for i in 0..50 {
        let (x, y, s, h) = (next(93) - 45, next(93) - 45, 1 + next(2), 10 + next(4));
        let (u, v) = (next(9) - 9, next(9) - 7);
        let (dx, dy) = (8 + next(2), 8 + next(2));
        let point = |u, v| {
            if i % 2 == 0 {
                [x + u * s, y + v * s]
            } else {
                [x - v * s, y + u * s]
            }
        };
        let left = point(u, v);
        let right = point(u + dx, v + dy);
        let (w, b) = if i % 2 == 0 { (32, 23) } else { (23, 32) };
        let stock = rect("stock", x, y, w * s, b * s, None);
        let j = sketch(
            &stock,
            &[
                circle("left", left, 5 * s, h * s),
                circle("right", right, 5 * s, h * s),
            ],
            h * s,
        );
        let body = match layered_section(&j) {
            Ok(c) => c,
            Err(e) => {
                errors.push((i, e));
                continue;
            }
        };
        let v = checked_moments(&body.body, true, |[u, v, _]| {
            let d = |[i, j]: [i64; 2]| (u - i as f64).hypot(v - j as f64);
            d(left) > (5 * s) as f64 && d(right) > (5 * s) as f64
        })
        .unwrap()[0];
        let expect = ((4 * w * b) as f64 - 50. * PI) * (s * s * s * h) as f64;
        assert!((v / expect - 1.).abs() < 1e-8);
    }
    assert!(errors.is_empty(), "{errors:?}");
}

#[test]
fn external_contact() {
    let j = sketch(
        &rect("stock", 0, 0, 32, 23, None),
        &[
            circle("left", [0, 0], 5, 12),
            circle("right", [6, 8], 5, 12),
        ],
        12,
    );
    let before = j.to_string();
    assert!(layered_section(&j).is_err());
    assert_eq!(before, j.to_string());
}

#[test]
fn disk_with_a_counterbore_and_an_offset_opening() {
    use solidcraft_trivariate::json::{self, Json};
    for (r, first, second) in [
        (30, [24, 40], [38, 46]),
        (30, [30, 18], [40, 24]),
        (35, [20, 30], [38, 46]),
        (35, [30, 18], [40, 24]),
    ] {
        let Json::Object(mut stock) = json::parse(&circle("outer", [r, r], r, 12)).unwrap() else {
            unreachable!()
        };
        for key in ["operation_id", "operation", "z_interval_mm"] {
            stock.remove(key);
        }
        let seat =
            circle("seat", first, 6, 12).replace("\"z_interval_mm\":[0,", "\"z_interval_mm\":[6,");
        let j = sketch(
            &Json::Object(stock).to_string(),
            &[
                circle("pilot", first, 4, 12),
                circle("other", second, 5, 12),
                seat,
            ],
            12,
        );
        let b = layered_section(&j).unwrap();
        let v = checked_moments(&b.body, true, |[x, y, z]| {
            let d = |[i, j]: [i64; 2]| (x - i as f64).hypot(y - j as f64);
            d([r, r]) < r as f64 && d(second) > 5. && d(first) > if z > 6. { 6. } else { 4. }
        })
        .unwrap()[0];
        let exact = PI * (12 * (r * r - 25) - 6 * (16 + 36)) as f64;
        assert!((v / exact - 1.).abs() < 1e-8);
    }
}
