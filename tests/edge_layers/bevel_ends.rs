//! Successive edits on a changed operand. SolidCraft 0.63 produced the
//! unmodified histories via solid.chamfer followed by a rim or cap finish.
use super::*;
use solidcraft_trivariate::{
    json::Json,
    section_patches::{
        floor_history::FloorRound,
        solidcraft_columns::{Construction, FinishRoute},
    },
};
use std::collections::BTreeSet;

const BOSS: &str = include_str!("../regressions/edge_layers/beveled_boss.export.json");
const FLOOR: &str = include_str!("../regressions/edge_layers/beveled_pocket.export.json");
const RIM: &str = include_str!("../regressions/edge_layers/beveled_rim.export.json");

// Integrate the area of parallel slices. At height z, let q be the
// horizontal setback. A diagonal end adds or removes a triangle q²/2.
// The two moments below are for a line or an independent quarter circle.
fn material(name: &str, profile: Finish, radius: f64) -> f64 {
    let pi = std::f64::consts::PI;
    let (a, b) = match profile {
        Finish::Bevel => (0.5, 1. / 3.),
        Finish::Round => (1. - pi / 4., 5. / 3. - pi / 2.),
    };
    let (u, v) = (a * radius.powi(2), b * radius.powi(3));
    match name {
        // Both ends against one bevel. Three other corners are mitres.
        BOSS => 88. * 62. * 18. + (38. * 27. - 8.) * 10. - 2. * (38. + 27. - 4.) * u + 2. * v,
        // One reentrant rail bounded by two prior bevels.
        FLOOR => 80. * 50. * 10. - (40. * 20. - 32.) * 6. + (40. - 8.) * u + v,
        // The opposite change in area for a single open entry rail.
        RIM => 80. * 50. * 10. - (40. * 26. - 50.) * 6. - (40. - 10.) * u + v,
        _ => unreachable!(),
    }
}

fn check(body: &WideNurbsBody, expected: f64) {
    body.validate_interface_orientation().unwrap();
    body.validate_structure().unwrap();
    let actual = measured(body);
    assert!(
        (actual / expected - 1.).abs() < 1e-10,
        "{actual} vs {expected}"
    );
}

#[test]
fn original_picks_survive_diagonal_terminals_and_the_continuing_face() {
    for (name, kind, size) in [
        (BOSS, Finish::Round, 1.),
        (FLOOR, Finish::Round, 1.),
        (RIM, Finish::Bevel, 0.5),
    ] {
        let input = parse(name).unwrap();
        let placed = Construction::plan(&input).unwrap().place().unwrap();
        assert_eq!(placed.route, FinishRoute::Layers);
        assert!(placed.layer_contacts.unwrap().is_empty());
        check(&placed.body, material(name, kind, size));
        for id in ["feature-3", "feature-4"] {
            assert!(placed.body.boundary_regions.iter().any(|region| {
                region.lineage.field("operation_id").and_then(Json::text) == Ok(id)
            }));
        }
        assert_eq!(input, parse(name).unwrap());
    }
}

pub(super) fn operand(name: &str) -> (WideNurbsBody, Vec<Edge>) {
    let mut h = parse(name).unwrap();
    let (prefix, edits) = FloorRound::split(&h).unwrap().unwrap();
    let stock = Construction::plan(&prefix).unwrap().build().unwrap();
    let out = edits.analysis_layers(&stock, 512).unwrap();
    let selected: BTreeSet<_> = out.origins.iter().filter_map(|row| row.1).collect();
    let Json::Object(ref mut obj) = h else {
        unreachable!()
    };
    let Some(Json::Object(script)) = obj.get_mut("script") else {
        unreachable!()
    };
    let Some(Json::Array(cmds)) = script.get_mut("commands") else {
        unreachable!()
    };
    cmds.pop();
    obj.insert("steps".into(), Json::Number("3".into()));
    let (_, first) = FloorRound::split(&h).unwrap().unwrap();
    let original = first.analysis_layers(&stock, 512).unwrap();
    (original.body, selected.into_iter().collect())
}

#[test]
fn rotated_and_scaled_oblique_caps_keep_the_complete_trimmed_profile() {
    let mut seed = 0x5ca7a9_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for name in [BOSS, FLOOR, RIM] {
        let (stock, edges) = operand(name);
        assert!(!edges.is_empty());
        for i in 0..18 {
            // A 3-4-5 rotation, each cyclic permutation and a fresh placement.
            let scale = 1 + next() % 6;
            let source = moved(stock.clone(), scale, next() % 151 - 75, i);
            let d = 4 + next() % 13;
            let size = Ratio::new(d * scale, 16).unwrap();
            let kind = if i % 2 == 0 {
                Finish::Round
            } else {
                Finish::Bevel
            };
            let fitted = fit(&source, &edges, kind, size, 512)
                .unwrap_or_else(|e| panic!("i={i} size={size:?} edges={edges:?}: {e}"));
            let actual: BTreeSet<_> = fitted.origins.iter().filter_map(|r| r.1).collect();
            assert_eq!(actual, edges.iter().copied().collect());
            let target = material(name, kind, d as f64 / 16.) * (scale as f64).powi(3);
            check(&fitted.body, target);
        }
    }
}

#[test]
fn inverted_land_and_stale_selection_refuse_without_rewriting_history() {
    for src in [
        BOSS.replace(r#""radius": "1""#, r#""radius": "2""#),
        BOSS.replace(r#""radius": "1""#, r#""radius": "2.25""#),
        FLOOR.replace("F2:-y|F2:-z", "F2:+y|F2:-z"),
        RIM.replace("F1:+z|F2:-y", "F1:+z|F1:-y"),
    ] {
        let input = parse(&src).unwrap();
        let before = input.clone();
        let result = Construction::plan(&input)
            .map_err(str::to_owned)
            .and_then(|op| op.place());
        assert!(result.is_err(), "{src}");
        assert_eq!(input, before);
    }
}

#[test]
fn narrow_bevel_on_the_changed_floor_uses_the_physical_contact_scale() {
    let source = FLOOR
        .replace(r#""type": "fillet""#, r#""type": "chamfer""#)
        .replace(r#""radius": "1""#, r#""distance": "0.01""#);
    let placed = Construction::plan(&parse(&source).unwrap())
        .unwrap()
        .place()
        .unwrap();
    assert_eq!(placed.route, FinishRoute::Layers);
    assert!(placed.layer_contacts.unwrap().is_empty());
    check(&placed.body, material(FLOOR, Finish::Bevel, 0.01));
}
