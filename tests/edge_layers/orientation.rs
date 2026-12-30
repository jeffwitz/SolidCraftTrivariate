use super::*;
use solidcraft_trivariate::section_patches::{
    floor_history::FloorRound,
    solidcraft_columns::{Construction, FinishRoute},
};
use std::collections::BTreeSet;

const RIMS: &str = include_str!("../regressions/edge_layers/oriented_rims.export.json");
const OUTER: &str = include_str!("../regressions/edge_layers/separated_outer.export.json");

#[test]
fn planar_tangents_and_opposite_landing_fans_in_one_body() {
    // First design has a planar net with a reversed corner triangle.
    // In the second, the two end fans constrain opposite landing faces.
    for text in [RIMS, OUTER] {
        let source = parse(text).unwrap();
        let placed = Construction::plan(&source).unwrap().place().unwrap();
        assert_eq!(placed.route, FinishRoute::Layers);
        assert!(placed.layer_contacts.unwrap().is_empty());
        placed.body.validate_interface_orientation().unwrap();
        placed.body.validate_structure().unwrap();
        let (prefix, edit) = FloorRound::split(&source).unwrap().unwrap();
        let b = Construction::plan(&prefix).unwrap().build().unwrap();
        let saved = b.to_json();
        let f = edit.analysis_layers(&b, 512).unwrap();
        assert_eq!(f.body, placed.body);
        assert!(edit.analysis_layers(&b, f.body.parents.len() - 1).is_err());
        assert_eq!(saved, b.to_json());
    }
    for bad in [
        RIMS.replace("F3:side", "F4:side"),
        OUTER.replace("F1:-z", "F1:+z"),
    ] {
        assert!(Construction::plan(&parse(&bad).unwrap()).is_err());
    }
}

#[test]
fn fifty_rotated_two_axis_operands_keep_the_selected_contacts() {
    let mut seed = 0x928ba421u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for text in [RIMS, OUTER] {
        let (prefix, edit) = FloorRound::split(&parse(text).unwrap()).unwrap().unwrap();
        let b = Construction::plan(&prefix).unwrap().build().unwrap();
        let pick = edit.analysis_layers(&b, 512).unwrap();
        let edges = |view: &solidcraft_trivariate::edge_layers::FittedView| {
            view.origins
                .iter()
                .filter_map(|row| row.1)
                .collect::<BTreeSet<_>>()
        };
        let chosen = edges(&pick);
        let selected: Vec<_> = chosen.iter().copied().collect();
        assert!(!selected.is_empty());
        for i in 0..25 {
            let scale = 1 + next() % 8;
            let source = moved(b.clone(), scale, next() % 233 - 116, i);
            let d = Ratio::new((12 + next() % 5) * scale, 20).unwrap();
            let kind = if i % 2 == 0 {
                Finish::Bevel
            } else {
                Finish::Round
            };
            let view = fit(&source, &selected, kind, d, 512)
                .unwrap_or_else(|e| panic!("scale {scale}, variant {i}, size {d:?}, {e}"));
            assert!(view.singular_vertices.is_empty());
            assert_eq!(edges(&view), chosen);
        }
    }
}
