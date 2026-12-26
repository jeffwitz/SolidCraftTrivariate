#[path = "../examples/column_height_closure.rs"]
#[allow(dead_code)]
mod closure;
#[path = "references/stations/mod.rs"]
mod data;
use closure::{close, screen};
use data::{circle, oracle::checked_moments, rect, sketch};
use solidcraft_trivariate::{
    constraint_system::Ratio,
    json::parse,
    section_patches::{
        columns::{aligned_layered_section, normalize_clocks},
        solidcraft_columns::decimal_recipe,
    },
};
use std::f64::consts::PI;

#[test]
fn same_side_must_be_finer_in_both_directions() {
    let recipe = decimal_recipe(
        &parse(include_str!(
            "regressions/timeline_columns/10_decimal_dimensions_plain.json"
        ))
        .unwrap(),
    )
    .unwrap();
    let (aligned, _) = normalize_clocks(&recipe).unwrap();
    let b = aligned_layered_section(&aligned).unwrap().body;
    let start = screen(&b).unwrap();
    assert_eq!(start.weights_failed, 0);
    assert_eq!(start.height_failed, 0);
    assert!(start.opposite_directions > 0);
    assert!(start.blocked > start.contour_failed);
    let c = close(&b).unwrap();
    let end = screen(&c).unwrap();
    assert_eq!(end.blocked, start.contour_failed);
    assert_eq!(end.opposite_directions, 0);
    assert!(end.blocked > 0);
    assert!(end.spans > start.spans);
    assert_eq!(close(&c).unwrap(), c);
    assert_eq!(b.boundary_regions, c.boundary_regions);
    assert_eq!(b.interfaces, c.interfaces);
}
#[test]
fn generated_incomparable_height_grids() {
    let mut seed = 1271_u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % 119 - 59
    };
    for i in 0..50 {
        let (x, y, s) = (rnd(), rnd(), 1 + i % 3);
        let (w, h) = if i % 2 == 0 { (32, 23) } else { (23, 32) };
        let recipe = sketch(
            &rect("block", x, y, w * s, h * s, None),
            &[circle("hole", [x, y], 5 * s, 12 * s)],
            12 * s,
        );
        let mut b = aligned_layered_section(&normalize_clocks(&recipe).unwrap().0)
            .unwrap()
            .body;
        let link = &b.interfaces[0];
        for (k, name) in [&link.first.parent_id, &link.second.parent_id]
            .iter()
            .enumerate()
        {
            let p = b.parents.iter_mut().find(|p| &p.id == *name).unwrap();
            let t = Ratio::new((1 + k) as i128, 3).unwrap();
            if !p.knots[2].contains(&t) {
                *p = p.insert_knot(2, t, 1).unwrap();
            }
        }
        assert!(screen(&b).unwrap().height_failed > 0);
        let c = close(&b).unwrap();
        assert_eq!(screen(&c).unwrap().blocked, 0);
        assert_eq!(close(&c).unwrap(), c);
        let volume = checked_moments(&c, true, |_| true).unwrap()[0];
        let expected = ((4 * w * h) as f64 - 25. * PI) * 12. * (s as f64).powi(3);
        assert!((volume / expected - 1.).abs() < 1e-8);
    }
}
#[test]
fn refuse_outside_extrusions() {
    let recipe = sketch(
        &rect("block", 0, 0, 20, 20, None),
        &[circle("hole", [0, 0], 4, 10)],
        10,
    );
    let b = aligned_layered_section(&normalize_clocks(&recipe).unwrap().0)
        .unwrap()
        .body;
    for mut j in [b.clone(), b].into_iter().enumerate() {
        if j.0 == 0 {
            j.1.interfaces[0].orientation.swap = true
        } else {
            j.1.parents[0].controls[0][2] += 1
        }
        let saved = j.1.clone();
        assert!(close(&j.1).is_err());
        assert_eq!(j.1, saved);
    }
}
