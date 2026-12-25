#[path = "references/stations/mod.rs"]
mod data;
use data::{circle, fields, oracle::checked_moments, poly, sketch};
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::columns::{bounded_columns, layered_section},
    tolerance::APPROX,
};
use std::f64::consts::PI;
fn check(recipe: Json, r: f64, d: f64, depth: f64, axis: usize) {
    let h = recipe.field("height_mm").unwrap().number::<f64>().unwrap();
    let (b, c) = bounded_columns(&recipe).unwrap();
    assert_eq!(c.len(), 1);
    let s = &c[0];
    assert_eq!(s.events, 2);
    assert_eq!(s.shift[1 - axis].to_f64(), Some(0.));
    let offset = s.shift[axis].to_f64().unwrap();
    let bound = s.bound_mm2.to_f64().unwrap();
    assert!(bound <= (APPROX.numerator as f64 / APPROX.denominator as f64).powi(2));
    assert!(offset.abs() > 0. && offset.abs() <= bound.sqrt());
    let a = d + offset;
    let cap = r * r * (a / r).acos() - a * (r * r - a * a).sqrt();
    let expected = PI * r * r * h - depth * cap;
    let v = checked_moments(&b.body, true, |_| true).unwrap()[0];
    assert!((v - expected).abs() < expected * 1e-8, "{v} vs {expected}");
}
#[test]
fn public_flat_and_control() {
    let p = parse(include_str!(
        "regressions/timeline_columns/7_disc_flat_irrational.json"
    ))
    .unwrap();
    assert!(layered_section(&p).is_err());
    check(p, 30., 25., 7., 0);
    let q = parse(include_str!(
        "regressions/timeline_columns/7_disc_flat_rational_control.json"
    ))
    .unwrap();
    assert!(bounded_columns(&q).unwrap().1.is_empty());
}
fn sample(x: i64, y: i64, s: i64, axis: usize, d: i64, h: i64) -> Json {
    let mut stock = parse(&circle("stock", [x, y], 30 * s, h)).unwrap();
    for k in ["operation_id", "operation", "z_interval_mm"] {
        fields(&mut stock).remove(k);
    }
    let points = [[d, -32], [32, -32], [32, 32], [d, 32]].map(|[a, b]| {
        if axis == 0 {
            [x + a * s, y + b * s]
        } else {
            [x - b * s, y + a * s]
        }
    });
    let cut = poly("edge", &points, Some(h));
    sketch(&stock.to_string(), &[cut], h)
}
#[test]
fn seeded_motions() {
    let mut seed = 98767_u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % 151 - 75
    };
    for i in 0..50 {
        let s = i % 2 + 1;
        let axis = (i / 2 % 2) as usize;
        let h = (12 + rnd().abs() % 8) * s;
        check(
            sample(rnd(), rnd(), s, axis, 25, h),
            (30 * s) as f64,
            (25 * s) as f64,
            h as f64,
            axis,
        );
    }
}
#[test]
fn tangent_and_unseparated_sweep_refuse() {
    let tangent = sample(0, 0, 1, 0, 30, 12);
    assert!(bounded_columns(&tangent).is_err());
    let mut r = sample(0, 0, 1, 0, 25, 12);
    let Json::Array(ops) = fields(&mut r).get_mut("operations").unwrap() else {
        panic!()
    };
    ops.push(parse(&circle("other", [24, 0], 2, 12)).unwrap());
    let before = r.clone();
    assert!(bounded_columns(&r).is_err());
    assert_eq!(r, before);
}
