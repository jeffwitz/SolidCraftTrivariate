//! Entire histories. No virtual planar cells, precomputed events or split arcs.
#[path = "references/stations/mod.rs"]
mod data;
#[path = "references/column_weights.rs"]
mod weights;
use data::{oracle::checked_moments, poly, sketch};
use solidcraft_trivariate::section_patches::columns::aligned_layered_section;
use solidcraft_trivariate::{json::Json, section_patches::columns::layered_section};
use std::f64::consts::PI;

fn raised(points: &[[i64; 2]], base: i64, top: i64) -> String {
    poly("step", points, Some(top))
        .replace("\"remove\"", "\"add\"")
        .replace(
            &format!(r#""z_interval_mm":[0,{top}]"#),
            &format!(r#""z_interval_mm":[{base},{top}]"#),
        )
}

fn check(recipe: &Json, volume: f64, inside: impl Fn([f64; 3]) -> bool) {
    verify(recipe, volume, false, inside)
}
fn verify(recipe: &Json, volume: f64, aligned: bool, inside: impl Fn([f64; 3]) -> bool) {
    let result = if aligned {
        let r = aligned_layered_section(recipe).unwrap_or_else(|e| panic!("{recipe} {e}"));
        weights::verify(&r.body);
        r
    } else {
        layered_section(recipe).unwrap()
    };
    assert!(result.shared_regions > 0);
    result.body.validate_structure().unwrap();
    result.body.validate_interface_orientation().unwrap();
    let v = checked_moments(&result.body, true, inside).unwrap()[0];
    assert!((v / volume - 1.).abs() < 1e-8, "{v} vs {volume}");
}

#[test]
fn seeded_transverse_cuts() {
    generated(false)
}
#[test]
fn seeded_weight_ratios() {
    generated(true)
}
fn generated(aligned: bool) {
    let mut seed = 1245637_u64;
    let mut next = |m| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % m
    };
    for i in 0..50 {
        let (x, y) = (next(160) - 80, next(160) - 80);
        let s = 1 + next(3);
        let (bottom, rise) = (6 + next(5), 6 + next(5));
        let (l, w, h) = (47 + next(12), 32 + next(10), bottom + rise);
        let (a, b, c, e) = (20 + next(3), l - 8, 6, w - 6);
        let (r, offset) = [(4, 0), (5, 3), (5, 4), (5, -3)][i % 4];
        let (cx, cy) = (a - offset, 14 + next(6));
        let profile = |p, q, u, v| {
            let mut pts = [[p, u], [q, u], [q, v], [p, v]].map(|[a, b]| {
                if i % 2 == 0 {
                    [x + s * a, y + s * b]
                } else {
                    [x - s * b, y + s * a]
                }
            });
            if i % 3 == 1 {
                pts.reverse();
            }
            pts
        };
        let center = if i % 2 == 0 {
            [x + s * cx, y + s * cy]
        } else {
            [x - s * cy, y + s * cx]
        };
        let outer = poly("outline", &profile(0, l, 0, w), None);
        let level = raised(&profile(a, b, c, e), s * bottom, s * h);
        let cut = data::circle("bore", center, r * s, s * h);
        let recipe = sketch(&outer, &[level, cut], s * bottom);
        let t = offset as f64 / r as f64;
        let segment = (r * r) as f64 * (t.acos() - t * (1. - t * t).sqrt());
        let volume = (bottom as f64 * ((l * w) as f64 - PI * (r * r) as f64)
            + rise as f64 * (((b - a) * (e - c)) as f64 - segment))
            * (s as f64).powi(3);
        verify(&recipe, volume, aligned, |[u, v, z]| {
            let (u, v) = ((u - x as f64) / s as f64, (v - y as f64) / s as f64);
            let (u, v) = if i % 2 == 0 { (u, v) } else { (v, -u) };
            let inside = |m, n, t: f64| (m as f64) < t && t < n as f64;
            let on_level = inside(a, b, u) && inside(c, e, v);
            inside(0, l, u)
                && inside(0, w, v)
                && inside(0, if on_level { s * h } else { s * bottom }, z)
                && (u - cx as f64).hypot(v - cy as f64) > r as f64
        });
    }
}

#[test]
fn crossing_two_edges_of_a_polygon() {
    let stock = poly("outer", &[[0, 0], [60, 0], [60, 40], [0, 40]], None);
    let add = raised(&[[20, 10], [45, 10], [45, 30], [20, 30]], 7, 17);
    let cut = poly("cut", &[[15, 5], [29, 5], [29, 16], [15, 16]], Some(17));
    let recipe = sketch(&stock, &[add, cut], 7);
    check(
        &recipe,
        7. * (2400. - 14. * 11.) + 10. * (25. * 20. - 9. * 6.),
        |[x, y, z]| {
            let inside = |a, b, c, d| a < x && x < b && c < y && y < d;
            !inside(15., 29., 5., 16.) && (z < 7. || inside(20., 45., 10., 30.))
        },
    );
}

#[test]
fn single_closed_non_circular_spline() {
    // Four polynomial quadratics on unequal knot intervals. In each quadrant
    // x=1-t², y=2t-t² in units of the half-width. The area is 5/6 per quadrant.
    let stock = poly("outline", &[[0, 0], [48, 0], [48, 32], [0, 32]], None);
    let add = raised(&[[21, 7], [39, 7], [39, 25], [21, 25]], 8, 16);
    let spline = r#"{"id":"spline","operation_id":"tool","operation":"remove",
        "z_interval_mm":[0,16],"nurbs_entities":[{"id":"loop","degree":2,
        "knots":[0,0,0,1,1,3,3,6,6,10,10,10],
        "controls":[[25,16,1],[25,12,1],[21,12,1],[17,12,1],[17,16,1],
        [17,20,1],[21,20,1],[25,20,1],[25,16,1]]}]}"#;
    let j = sketch(&stock, &[add, spline.into()], 8);
    let area = 4. * 5. / 6. * 16.;
    check(&j, 8. * (48. * 32. + 18. * 18. - 1.5 * area), |[x, y, z]| {
        let (u, v) = ((x - 21.).abs() / 4., (y - 16.).abs() / 4.);
        let outside = u >= 1. || v >= 1. || (1. - u).sqrt() + (1. - v).sqrt() < 1.;
        outside && (z < 8. || (x > 21. && x < 39. && y > 7. && y < 25.))
    });
}

#[test]
fn unsafe_events_and_reordered_cuts_refuse_atomically() {
    let stock = poly("outer", &[[0, 0], [60, 0], [60, 40], [0, 40]], None);
    let add = raised(&[[20, 10], [45, 10], [45, 30], [20, 30]], 7, 17);
    let valid = data::circle("cut", [20, 20], 5, 17);
    let mut examples = vec![sketch(&stock, &[valid, add.clone()], 7)];
    for tool in [
        data::circle("tangent", [15, 20], 5, 17),
        data::circle("irrational", [19, 20], 5, 17),
        data::circle("vertex", [17, 14], 5, 17),
        data::circle("outside", [20, 1], 5, 17),
        data::circle("overrun", [20, 20], 5, 18),
        poly(
            "corner",
            &[[10, 10], [50, 10], [50, 26], [10, 26]],
            Some(17),
        ),
        poly(
            "collinear",
            &[[12, 14], [20, 14], [20, 26], [12, 26]],
            Some(17),
        ),
    ] {
        examples.push(sketch(&stock, &[add.clone(), tool], 7));
    }
    for recipe in examples {
        let before = recipe.to_string();
        assert!(layered_section(&recipe).is_err(), "{before}");
        assert_eq!(before, recipe.to_string());
    }
}

#[test]
fn inconsistent_closed_weight_cycle_refuses_without_changing_exact_history() {
    let stock = data::rect("plate", 0, 0, 20, 20, None);
    let bore = data::circle("hole", [0, 0], 4, 12);
    let recipe = sketch(&stock, &[bore], 12);
    let before = recipe.to_string();
    let err = aligned_layered_section(&recipe).unwrap_err();
    assert!(err.contains("incompatible closed weight cycle"), "{err}");
    assert_eq!(before, recipe.to_string());
    assert!(layered_section(&recipe).is_ok());
}
