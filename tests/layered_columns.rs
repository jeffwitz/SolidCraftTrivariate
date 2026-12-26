//! Reference measures on physical columns, independent of parameter subdivisions.
#[path = "references/stations/mod.rs"]
mod data;
#[path = "regressions/disconnected_columns.rs"]
mod disconnected_columns;
use data::{circle, oracle::checked_moments, rect, sketch};
use solidcraft_trivariate::{
    json::Json,
    section_patches::{columns::layered_section, quality::refined_section},
};
use std::f64::consts::PI;

fn feature(text: String, add: bool, a: i64, b: i64) -> String {
    text.replace(
        &format!(r#""z_interval_mm":[0,{b}]"#),
        &format!(r#""z_interval_mm":[{a},{b}]"#),
    )
    .replace("\"remove\"", if add { "\"add\"" } else { "\"remove\"" })
}

fn volume(j: &Json, expected: f64, inside: impl Fn([f64; 3]) -> bool) -> usize {
    let result = layered_section(j).unwrap();
    let body = &result.body;
    body.validate_interface_orientation().unwrap();
    let s = body.validate_structure().unwrap();
    assert_eq!(
        s.spans,
        result.reports.iter().map(|r| r.after).sum::<usize>()
    );
    let v = checked_moments(body, true, inside).unwrap()[0];
    assert!((v / expected - 1.).abs() < 1e-8, "{v} vs {expected}");
    assert!(result.shared_regions > 0);
    result.shared_regions
}

#[test]
fn continuous_columns_and_raised_material() {
    for s in [1, 2] {
        let (x, y) = (13 * s, -9 * s);
        let stock = rect("stock", x, y, 20 * s, 20 * s, None);
        for add in [false, true] {
            let (a, b) = if add {
                (12 * s, 18 * s)
            } else {
                (6 * s, 12 * s)
            };
            let op = feature(circle("disk", [x, y], 4 * s, b), add, a, b);
            let j = sketch(&stock, &[op], 12 * s);
            assert!(refined_section(&j).is_err());
            let expected =
                (40. * 40. * 12. + if add { 1. } else { -1. } * PI * 16. * 6.) * (s as f64).powi(3);
            volume(&j, expected, |[u, v, z]| {
                let disk = (u - x as f64).hypot(v - y as f64) < (4 * s) as f64;
                let top = if disk {
                    if add {
                        18
                    } else {
                        6
                    }
                } else {
                    12
                };
                z > 0. && z < (top * s) as f64
            });
        }
    }
}

#[test]
fn nested_removals_commute() {
    let stock = rect("stock", 0, 0, 20, 20, None);
    let bore = circle("bore", [0, 0], 3, 12);
    let entry = feature(circle("entry", [0, 0], 7, 12), false, 7, 12);
    let a = sketch(&stock, &[bore.clone(), entry.clone()], 12);
    let b = sketch(&stock, &[entry, bore], 12);
    assert_eq!(
        layered_section(&a).unwrap().body,
        layered_section(&b).unwrap().body
    );
    volume(&a, 19200. - PI * (49. * 5. + 9. * 7.), |[x, y, z]| {
        x.hypot(y) > if z < 7. { 3. } else { 7. }
    });
}

#[test]
fn seeded_separating_lines() {
    let mut seed = 20261224_u64;
    let mut next = |m| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % m
    };
    for i in 0..50 {
        let (x, y, a, b, h) = (
            next(40) - 20,
            next(40) - 20,
            10 + next(16),
            12 + next(9),
            4 + next(7),
        );
        let offset = next(a) - a / 2;
        let turn = i % 2 == 1;
        let s = 1 + next(3);
        let outline = |id, l, r, p, q, cut| {
            let pts = [[l, p], [r, p], [r, q], [l, q]].map(|[u, v]| {
                if turn {
                    [x - s * v, y + s * u]
                } else {
                    [x + s * u, y + s * v]
                }
            });
            data::poly(id, &pts, cut)
        };
        let stock = outline("s", -a, a, -b, b, None);
        let tool = outline("cut", offset, a + 1, -b - 1, b + 1, Some(2 * h * s));
        let j = sketch(&stock, &[feature(tool, false, h * s, 2 * h * s)], 2 * h * s);
        let expected = (2 * b * h * (3 * a + offset) * s * s * s) as f64;
        volume(&j, expected, |[u, v, z]| {
            let t = if turn { v - y as f64 } else { u - x as f64 };
            t < (offset * s) as f64 || z < (h * s) as f64
        });
    }
}

#[test]
fn seeded_curved_columns() {
    let mut seed = 261224_u64;
    let mut next = |m| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % m
    };
    for i in 0..50 {
        let (x, y) = (next(120) - 60, next(120) - 60);
        let (r, h, d) = (3 + next(4), 10 + next(5), 4 + next(4));
        let (cx, cy) = (x + next(7) - 3, y + next(7) - 3);
        let add = i % 2 == 0;
        let (a, b, top) = if add {
            (h, h + d, h + d)
        } else {
            (h - d, h, h - d)
        };
        let stock = rect("outer", x, y, 20, 20, None);
        let op = feature(circle("round", [cx, cy], r, b), add, a, b);
        let j = sketch(&stock, &[op], h);
        let expected = (40 * 40 * h) as f64 + PI * (r * r * (top - h)) as f64;
        volume(&j, expected, |[u, v, z]| {
            let disk = (u - cx as f64).hypot(v - cy as f64) < r as f64;
            z > 0. && z < (if disk { top } else { h }) as f64
        });
    }
}

#[test]
fn oblique_bottom_cut_retains_floor_identity() {
    let stock = rect("stock", 0, 0, 20, 20, None);
    // x+y=10 cuts off a triangle with legs of length 30.
    let tool = data::poly(
        "separator",
        &[[-40, 50], [50, -40], [100, 10], [10, 100]],
        Some(6),
    );
    let j = sketch(&stock, &[tool], 12);
    volume(&j, 19200. - 450. * 6., |[x, y, z]| x + y < 10. || z > 6.);
    let result = layered_section(&j).unwrap();
    let mut floors = 0;
    for wall in result.body.boundary_regions {
        if wall.lineage.field("role").unwrap().text().unwrap() == "pocket_floor" {
            assert_eq!(
                wall.lineage.field("operation_id").unwrap().text().unwrap(),
                "separator-op"
            );
            assert!(!wall.region.upper);
            floors += 1;
        }
    }
    assert!(floors > 0);
}

#[test]
fn refusal_is_atomic() {
    let stock = rect("stock", 0, 0, 20, 20, None);
    for tool in [
        rect("coincident", 18, 18, 2, 2, Some(6)),
        rect("touch", 20, 0, 5, 20, Some(6)),
        circle("tangent", [16, 0], 4, 12),
        circle("crossing", [18, 0], 4, 12),
        rect("outside", 32, 0, 4, 4, Some(12)),
        feature(rect("gap", 0, 0, 6, 6, Some(9)), false, 3, 9),
        feature(circle("floating", [0, 0], 4, 18), true, 14, 18),
    ] {
        let j = sketch(&stock, &[tool], 12);
        let bytes = j.to_string();
        assert!(layered_section(&j).is_err(), "{bytes}");
        assert_eq!(bytes, j.to_string());
    }
}
#[test]
fn seeded_material_overlay() {
    let mut seed = 8997_u64;
    let mut draw = |m| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % m
    };
    for i in 0..50 {
        let (x, y, s, h) = (draw(40) - 20, draw(40) - 20, 1 + draw(3), 10 + draw(4));
        let turn = i % 2 == 1;
        let box2 = |name, l, r, b, t, cut| {
            let p = [[l, b], [r, b], [r, t], [l, t]].map(|[a, b]| {
                if turn {
                    [x - s * b, y + s * a]
                } else {
                    [x + s * a, y + s * b]
                }
            });
            data::poly(name, &p, cut)
        };
        let stock = box2("stock", -20, 20, -20, 20, None);
        let (l, b) = match i % 5 {
            0 => (12, 12),
            1 => (12, -8),
            2 => (-8, -10),
            3 => (-8, -5),
            _ => (-24, -24),
        };
        let (r, t) = match i % 5 {
            0 => (24, 24),
            1 => (24, 8),
            2 => (6, 4),
            3 => (26, 7),
            _ => (-10, 24),
        };
        let a = box2("a", l, r, b, t, Some(4 * s));
        let both = i % 5 >= 2;
        let mut ops = vec![a];
        if both {
            ops.push(box2("b", -14, 0, -2, 12, Some(6 * s)))
        }
        let j = sketch(&stock, &ops, h * s);
        let area = (r.min(20) - l.max(-20)) * (t.min(20) - b.max(-20));
        let overlap = (r.min(0) - l.max(-14)).max(0) * (t.min(12) - b.max(-2)).max(0);
        let expected =
            (1600 * h - 4 * area - if both { 196 * 6 - 4 * overlap } else { 0 }) * s.pow(3);
        volume(&j, expected as f64, |[u, v, z]| {
            let (u, v) = ((u - x as f64) / s as f64, (v - y as f64) / s as f64);
            let (a, bp) = if turn { (v, -u) } else { (u, v) };
            let in_a = a > l as f64 && a < r as f64 && bp > b as f64 && bp < t as f64;
            let in_b = both && -14. < a && a < 0. && -2. < bp && bp < 12.;
            (!in_a || z > (4 * s) as f64) && (!in_b || z > (6 * s) as f64)
        });
    }
}
#[test]
fn drilled_level_and_four_events() {
    for s in [1, 2] {
        let stock = rect("plate", 0, 0, 30 * s, 20 * s, None);
        let add = feature(
            rect("level", 0, 0, 12 * s, 10 * s, Some(16 * s)),
            true,
            8 * s,
            16 * s,
        );
        let bore = circle("hole", [0, 0], 4 * s, 16 * s);
        let j = sketch(&stock, &[add.clone(), bore], 8 * s);
        volume(
            &j,
            (2400. * 8. + 480. * 8. - PI * 16. * 16.) * s.pow(3) as f64,
            |[x, y, z]| {
                x.hypot(y) > (4 * s) as f64
                    && (z < (8 * s) as f64
                        || (x.abs() < (12 * s) as f64 && y.abs() < (10 * s) as f64))
            },
        );
        let slot = rect("slot", 0, 0, 20 * s, 6 * s, Some(16 * s));
        let j = sketch(&stock, &[add, slot], 8 * s);
        volume(
            &j,
            ((2400 - 480 + 24 * 8) * 8 * s.pow(3)) as f64,
            |[x, y, z]| {
                (x.abs() > (20 * s) as f64 || y.abs() > (6 * s) as f64)
                    && (z < (8 * s) as f64
                        || (x.abs() < (12 * s) as f64 && y.abs() < (10 * s) as f64))
            },
        );
    }
}
