#[path = "references/stations/mod.rs"]
mod data;
use data::{fields, oracle::checked_moments};
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::columns::{bounded_columns, layered_section},
};
use std::f64::consts::PI;
const POCKETS: &str = include_str!("regressions/timeline_columns/8_two_pockets_plus_bore.json");
const PAD: &str = include_str!("regressions/timeline_columns/9_hole_across_pad_plus_bore.json");
fn rows(j: &mut Json) -> &mut [Json] {
    let Json::Array(v) = j else { panic!() };
    v
}
fn transform(source: &str, x: i64, y: i64, s: i64, turn: bool) -> Json {
    let mut recipe = parse(source).unwrap();
    let shift = |row: &mut Json| {
        let p = rows(row);
        let w = p.get(2).map_or(1, |w| w.number::<i64>().unwrap());
        let [a, b] = [0, 1].map(|i| p[i].number::<i64>().unwrap() * s);
        let [u, v] = if turn { [-b, a] } else { [a, b] };
        p[0] = Json::Number((u + w * x).to_string());
        p[1] = Json::Number((v + w * y).to_string());
    };
    let scale = |v: &mut Json| *v = Json::Number((s * v.number::<i64>().unwrap()).to_string());
    scale(fields(&mut recipe).get_mut("height_mm").unwrap());
    for (name, o) in fields(&mut recipe) {
        let loops = match name.as_str() {
            "outer" => std::slice::from_mut(o),
            "operations" => rows(o),
            _ => continue,
        };
        for l in loops {
            for (key, v) in fields(l) {
                match key.as_str() {
                    "vertices" => rows(v).iter_mut().for_each(shift),
                    "nurbs_entities" => {
                        for e in rows(v) {
                            rows(fields(e).get_mut("controls").unwrap())
                                .iter_mut()
                                .for_each(shift)
                        }
                    }
                    "z_interval_mm" => rows(v).iter_mut().for_each(scale),
                    _ => {}
                }
            }
        }
    }
    recipe
}
fn check(j: Json, pad: bool, s: f64, turn: bool) {
    let (a, c) = bounded_columns(&j).unwrap();
    let expected = if pad {
        assert_eq!(c.len(), 1);
        let d = 2. + c[0].shift[turn as usize].to_f64().unwrap() / s;
        let outside = 36. * (d / 6.).acos() - d * (36. - d * d).sqrt();
        80. * 60. * 12. + 25. * 33. * 8. - 72. * PI * 12. - (36. * PI - outside) * 8.
    } else {
        assert!(c.is_empty());
        80. * 60. * 12. - (20. * 18. - 6. * 12.) * 5. - 20. * 22. * 8. - 9. * PI * 12.
    };
    let v = checked_moments(&a.body, true, |_| true).unwrap()[0] / s.powi(3);
    assert!((v - expected).abs() < expected * 1e-8, "{v} vs {expected}");
}
#[test]
fn public_and_rotated() {
    for (f, pad) in [(POCKETS, false), (PAD, true)] {
        check(parse(f).unwrap(), pad, 1., false);
        check(transform(f, -27, 13, 2, true), pad, 2., true);
    }
}
#[test]
fn near_misses() {
    let j = parse(PAD).unwrap();
    assert!(layered_section(&j).is_err());
    let contact = parse(&POCKETS.replace("[9,11,1]", "[12,11,1]")).unwrap();
    let saved = contact.clone();
    assert!(bounded_columns(&contact).is_err());
    assert_eq!(contact, saved);
}
#[test]
fn seeded_placements() {
    let mut seed = 72383_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % 137 - 68
    };
    for i in 0..50 {
        let turn = i % 2 == 0;
        let s = 1 + i % 3;
        let a = transform(POCKETS, next(), next(), s, turn);
        check(a, false, s as f64, turn);
    }
}
