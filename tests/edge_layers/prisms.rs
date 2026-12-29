//! Partial circular strips must agree on their seams even when transporting
//! the numerical parameter to opposite walls has no finite fixed point.
use super::*;
use solidcraft_trivariate::section_patches::{
    floor_history::FloorRound, solidcraft_columns::Construction,
};

#[test]
fn prism_strip_closure_is_local_and_preserves_every_source_region() {
    let input = include_str!("../regressions/edge_layers/hub_fillet_top.export.json");
    let (prefix, edit) = FloorRound::split(&parse(input).unwrap()).unwrap().unwrap();
    let b = Construction::plan(&prefix).unwrap().build().unwrap();
    let before = b.clone();
    let budget = 256;
    let v = SharpView::from_body(&b, budget).unwrap();
    assert!(v.cells.len() <= budget);
    let regions = v
        .regions
        .values()
        .copied()
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(regions, (0..b.boundary_regions.len()).collect());
    let mut seed = 0x9f1737_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for n in 0..50 {
        let scale = 1 + next() % 10;
        let model = moved(b.clone(), scale, next() % 101 - 50, n);
        let another = SharpView::from_body(&model, budget).unwrap();
        assert_eq!(v.turns, another.turns);
        assert_eq!(v.cells, another.cells);
        assert_eq!(v.regions, another.regions);
    }
    let f = edit.analysis_layers(&b, budget).unwrap();
    let edges: Vec<_> = f
        .origins
        .iter()
        .filter_map(|s| s.1)
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    assert!(!edges.is_empty() && edges.iter().all(|e| v.turns[e] == Turn::Convex));
    let rotated = moved(b.clone(), 3, 23, 2);
    let other = fit(
        &rotated,
        &edges,
        Finish::Round,
        Ratio::new(9, 2).unwrap(),
        budget,
    )
    .unwrap();
    assert_eq!(f.body.interfaces.len(), other.body.interfaces.len());
    assert_eq!(f.body.parents.len(), other.body.parents.len());
    assert!(f.singular_vertices.is_empty() && other.singular_vertices.is_empty());
    assert!(SharpView::from_body(&b, 1).is_err());
    let mut broken = b.clone();
    broken.interfaces.pop();
    assert!(SharpView::from_body(&broken, budget).is_err());
    assert_eq!(b, before);
}
