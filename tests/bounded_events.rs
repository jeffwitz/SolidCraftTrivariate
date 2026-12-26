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

use solidcraft_trivariate::section_patches::columns::bounded_columns;

#[test]
fn distant_bore_does_not_change_the_certificate() {
    let mut prior: Option<(_, f64)> = None;
    for (text, extra) in [
        (
            include_str!("regressions/external_overlay/2_bounded_open_circle.json"),
            0.,
        ),
        (
            include_str!("regressions/external_overlay/2_bounded_open_circle_plus_bore.json"),
            PI * 25. * 12.,
        ),
    ] {
        let j = solidcraft_trivariate::json::parse(text).unwrap();
        let (answer, m) = bounded_columns(&j).unwrap();
        assert_eq!(m.len(), 1);
        assert_eq!(m[0].operation_id, "f2-op");
        let v = checked_moments(&answer.body, true, |_| true).unwrap()[0];
        if let Some((ref old, w)) = prior {
            assert_eq!(&m[0].shift, old);
            assert!((v + extra - w).abs() < 1e-6);
        } else {
            prior = Some((m[0].shift.clone(), v))
        }
    }
}

#[test]
fn swept_contact_is_not_a_remote_profile() {
    let stock = rect("stock", 0, 0, 20, 20, None);
    let j = sketch(
        &stock,
        &[
            circle("moving", [19, 0], 4, 12),
            circle("fixed", [12, 0], 3, 12),
        ],
        12,
    );
    let before = j.to_string();
    assert!(bounded_columns(&j).unwrap_err().contains("swept curved"));
    assert_eq!(before, j.to_string());
}

#[test]
fn seeded_independent_motions() {
    let mut state = 447807_u64;
    let mut next = |m| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64 % m
    };
    for k in 0..50 {
        let (x, y, s, h) = (next(123) - 60, next(101) - 50, 1 + next(2), 10 + next(5));
        let turn = k % 2 == 1;
        let stock = rect(
            "stock",
            x,
            y,
            if turn { 30 * s } else { 40 * s },
            if turn { 40 * s } else { 30 * s },
            None,
        );
        let side = |sign| {
            if turn {
                [x, y + 39 * s * sign]
            } else {
                [x + 39 * s * sign, y]
            }
        };
        let j = sketch(
            &stock,
            &[
                circle("first", side(1), 4 * s, h * s),
                circle("second", side(-1), 4 * s, h * s),
            ],
            h * s,
        );
        let (a, certs) = bounded_columns(&j).unwrap();
        assert_eq!(certs.len(), 2);
        let mut area = 4800. * (s * s) as f64;
        for (c, sign) in certs.iter().zip([1., -1.]) {
            assert_eq!(c.events, 2);
            assert!(c.bound_mm2.to_f64().unwrap() <= approx_mm().powi(2));
            let d = s as f64 - sign * c.shift[usize::from(turn)].to_f64().unwrap();
            let r = (4 * s) as f64;
            area -= r * r * (PI - (d / r).acos()) + d * (r * r - d * d).sqrt();
        }
        let v = checked_moments(&a.body, true, |_| true).unwrap()[0];
        assert!((v / (area * (h * s) as f64) - 1.).abs() < 1e-8);
    }
}
