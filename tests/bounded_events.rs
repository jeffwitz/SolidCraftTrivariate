//! Independent circular-segment measures, not construction predicates.
#[path = "references/stations/mod.rs"]
mod data;
use data::{circle, oracle::checked_moments, rect, sketch};
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    section_patches::columns::{bounded_layered_section, layered_section},
    tolerance::approx_mm,
};
use std::f64::consts::PI;

#[test]
fn seeded_irrational_event_pairs() {
    let mut state = 893734_u64;
    let mut next = |m| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64 % m
    };
    for k in 0..50 {
        let (x, y, s, h) = (next(91) - 45, next(77) - 34, 1 + next(2), 9 + next(4));
        let turn = k % 2 == 1;
        let stock = rect("outer", x, y, 20 * s, 20 * s, None);
        let offset = next(9) - 4;
        let (cx, cy) = if turn {
            (x - s * offset, y + 19 * s)
        } else {
            (x + 19 * s, y + s * offset)
        };
        let cut = circle("tool", [cx, cy], 4 * s, h * s);
        let recipe = sketch(&stock, &[cut], h * s);
        assert!(layered_section(&recipe).is_err());
        let (answer, cert) = bounded_layered_section(&recipe).unwrap();
        let c = cert.unwrap();
        assert_eq!(c.events, 2);
        assert!(c.bound_mm2.to_f64().unwrap() <= approx_mm().powi(2));
        let [dx, dy] = c.shift.map(|v| v.to_f64().unwrap());
        let (cx, cy) = (cx as f64 + dx, cy as f64 + dy);
        let r = (4 * s) as f64;
        let d = s as f64 - if turn { dy } else { dx };
        let removed = r * r * (PI - (d / r).acos()) + d * (r * r - d * d).sqrt();
        let expected = ((40 * s).pow(2) as f64 - removed) * (s * h) as f64;
        let got =
            checked_moments(&answer.body, true, |[u, v, _]| (u - cx).hypot(v - cy) > r).unwrap()[0];
        assert!((got / expected - 1.).abs() < 1e-8, "{got} {expected}");
    }
}

#[test]
fn contacts_stay_refused_and_exact_stays_exact() {
    let stock = rect("stock", 0, 0, 20, 20, None);
    for p in [[16, 0], [24, 0], [20, 16]] {
        let j = sketch(&stock, &[circle("tool", p, 4, 12)], 12);
        let before = j.to_string();
        assert!(bounded_layered_section(&j).is_err());
        assert_eq!(before, j.to_string());
    }
    let j = sketch(&stock, &[circle("tool", [0, 0], 4, 12)], 12);
    let (a, c) = bounded_layered_section(&j).unwrap();
    assert!(c.is_none());
    assert_eq!(
        a.body.to_json(),
        layered_section(&j).unwrap().body.to_json()
    );
}
