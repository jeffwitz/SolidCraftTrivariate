use super::*;
use solidcraft_trivariate::section_patches::{
    floor_history::FloorRound,
    solidcraft_columns::{Construction, FinishRoute, Placement},
};

fn place(text: &str) -> Result<Placement, String> {
    let j = parse(text)?;
    Construction::plan(&j).map_err(str::to_owned)?.place()
}

fn run_edges(model: &WideNurbsBody, selections: &[Edge], radius: i128) {
    let fitted = fit(
        model,
        selections,
        Finish::Round,
        Ratio::new(radius, 1).unwrap(),
        512,
    )
    .unwrap();
    assert!(fitted.singular_vertices.is_empty());
    assert_eq!(
        fitted
            .origins
            .iter()
            .filter_map(|v| v.1)
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        selections.len()
    );
}

#[test]
fn the_default_constructor_keeps_compact_charts_and_curve_identity() {
    let vertical = include_str!("../regressions/edge_layers/design_fillet_vertical.export.json");
    let rim = include_str!("../regressions/edge_layers/design_fillet_rim.export.json");
    let floor = include_str!("../regressions/edge_layers/design_chamfer_floor.export.json");
    let mixed = include_str!("../regressions/edge_layers/design_chamfer_mixed.export.json");
    let placed = place(floor).unwrap();
    assert_eq!(placed.route, FinishRoute::Compact);
    let (source, finish) = FloorRound::split(&parse(floor).unwrap()).unwrap().unwrap();
    let b = Construction::plan(&source).unwrap().build().unwrap();
    assert_eq!(placed.body, finish.apply(&b).unwrap());
    for text in [vertical, rim, mixed] {
        let placed = place(text).unwrap();
        assert_eq!(placed.route, FinishRoute::Layers);
        assert!(placed.layer_contacts.unwrap().is_empty());
    }
    for bad in [
        vertical.replace("F2:side:l2", "F2:side:l1"),
        vertical.replace("F2:side:l2", "F2:side:l21"),
        vertical.replace("F2:side:l2", "F1:side:l2"),
        vertical.replace("F2:side:l2", "F2:side:l3"),
        vertical.replace("F2:side:l2", "F2:side:"),
        vertical.replace(
            "\"id\": 3, \"name\": \"Fillet1\"",
            "\"id\": 2, \"name\": \"Fillet1\"",
        ),
        rim.replace("F2:top", "F2:start"),
        rim.replace("F2:top", "F2:bottom"),
        floor.replace("F4:side:c1", "F4:side:c2"),
        floor.replace("F4:side:c1", "F4:side:c1/2"),
        mixed.replace("F1:+z|F4:side:c1", "F1:+z|F4:side:l1"),
    ] {
        assert!(place(&bad).is_err(), "accepted stale identity in {bad}");
    }
}

#[test]
fn sketch_witnesses_are_checked_after_resizing_and_translation() {
    let template = include_str!("../regressions/edge_layers/design_fillet_vertical.export.json");
    let mut seed = 0x9fe5a9_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for n in 0..50 {
        let dimensions = [18 + next() % 83, 17 + next() % 71, 9 + next() % 50];
        let r = 1 + next() % 6;
        let name = format!("l{}", 100 + n);
        let text = template
            .replace("40.0", &dimensions[0].to_string())
            .replace("25.0", &dimensions[1].to_string())
            .replace("12.7", &dimensions[2].to_string())
            .replace("6.35", &(dimensions[2] / 2).to_string())
            .replace("l2", &name)
            .replace("1 mm", &format!("{r} mm"));
        let (prefix, edit) = FloorRound::split(&parse(&text).unwrap()).unwrap().unwrap();
        let base = Construction::plan(&prefix).unwrap().build().unwrap();
        let view = edit.analysis_layers(&base, 32).unwrap();
        let edges = view
            .origins
            .iter()
            .filter_map(|(_, e)| *e)
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(edges.len(), 1);
        let scale = 1 + next() % 6;
        let body = moved(base, scale, next() % 101 - 50, n);
        run_edges(&body, &edges.into_iter().collect::<Vec<_>>(), r * scale);
    }
}

#[test]
fn following_a_tangent_chain_twice_keeps_the_union_but_checks_both_picks() {
    let txt = include_str!("../regressions/edge_layers/join_fillet_then_1.export.json");
    let original = place(txt).unwrap();
    assert_eq!(original.route, FinishRoute::Layers);
    for pick in ["F2:-x", "F2:+x"] {
        let stale = txt.replace(&format!("F2:+z|{pick}"), "F2:+z|F2:+y");
        if stale != txt {
            assert!(place(&stale).is_err());
        }
    }
    let repeated = txt
        .replace("F2:+z|F2:-x", "F2:+z|F2:-y")
        .replace("[-16.0, 0.5, 16.0]", "[3.0, -13.0, 16.0]");
    assert!(place(&repeated).is_err());
    assert_eq!(original.body, place(txt).unwrap().body);
}

#[test]
fn misplaced_witness_cannot_change_a_finish_or_its_evidence() {
    let text = include_str!("../regressions/edge_layers/y_marche_aretes_verticales_R3.export.json");
    let candidate = place(text).unwrap();
    assert_eq!(candidate.route, FinishRoute::Layers);
    assert_eq!(candidate.layer_contacts.unwrap().len(), 2);
    let three = include_str!("../regressions/edge_layers/y_trois_chanfreins_un_coin.export.json");
    let candidate = place(three).unwrap();
    assert_eq!(candidate.route, FinishRoute::Layers);
    assert_eq!(
        planar_volume::volume(&candidate.body),
        num_rational::BigRational::from_integer(39726.into())
    );
}

#[test]
fn an_open_upright_history_uses_the_local_view_but_still_checks_every_pick() {
    let source = include_str!("../regressions/edge_layers/open_upright_chain.export.json");
    let placed = place(source).unwrap();
    assert_eq!(placed.route, FinishRoute::Layers);
    assert!(placed.layer_contacts.unwrap().is_empty());
    let (prefix, edit) = FloorRound::split(&parse(source).unwrap()).unwrap().unwrap();
    let sharp = Construction::plan(&prefix).unwrap().build().unwrap();
    let before = sharp.clone();
    let proof = edit.analysis_layers(&sharp, 4096).unwrap();
    assert_eq!(placed.body, proof.body);
    let selected = proof
        .origins
        .iter()
        .filter_map(|s| s.1)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(selected.len(), 2);
    let transform = moved(sharp.clone(), 2, 17, 2);
    let other = fit(
        &transform,
        &selected.into_iter().collect::<Vec<_>>(),
        Finish::Round,
        Ratio::new(3, 1).unwrap(),
        256,
    )
    .unwrap();
    assert_eq!(proof.origins, other.origins);
    let stale = source.replace("F2:-x", "F1:-x");
    assert_ne!(source, stale);
    assert!(place(&stale).is_err());
    assert_eq!(sharp, before);
}
