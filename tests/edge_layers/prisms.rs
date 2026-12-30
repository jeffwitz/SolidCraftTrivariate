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

#[test]
fn transition_rings_keep_both_minor_radii_on_a_multispan_prism() {
    use num_rational::BigRational as Q;
    let input = include_str!("../regressions/edge_layers/multispan_ring.export.json");
    let (prefix, edit) = FloorRound::split(&parse(input).unwrap()).unwrap().unwrap();
    let b = Construction::plan(&prefix).unwrap().build().unwrap();
    assert!(b.parents.iter().any(|p| p.shape[2] > 2));
    let before = b.clone();
    let v = edit.analysis_layers(&b, 256).unwrap();
    assert!(v.singular_vertices.is_empty());
    let mut walls = std::collections::BTreeSet::new();
    let mut edges = std::collections::BTreeSet::new();
    let q = |a: i64| Q::from_integer(a.into());
    for (f, (_, edge)) in v.body.boundary_regions.iter().zip(&v.origins) {
        let Some(e) = *edge else {
            continue;
        };
        edges.insert(e);
        let r = &f.region;
        let p = v.body.parents.iter().find(|p| p.id == r.parent_id).unwrap();
        let mut uvw = [Ratio::zero(); 3];
        uvw[r.axis] = if r.upper { Ratio::one() } else { Ratio::zero() };
        for (i, [a, b]) in [[1, 2], [0, 2], [0, 1]][r.axis].into_iter().zip(r.domain) {
            uvw[i] = Ratio::new(
                a.numerator() * b.denominator() + b.numerator() * a.denominator(),
                2 * a.denominator() * b.denominator(),
            )
            .unwrap();
        }
        let [x, y, z] = p.evaluate(uvw).unwrap().point;
        let axis = if x < q(0) { -11 } else { 8 };
        walls.insert(axis);
        let radial = (x - q(axis)).pow(2) + (y - q(11)).pow(2);
        // Tool radius 2, opening at z=27, round 5/4. The meridian
        // is the inner quadrant of the circle centred at (13/4,103/4).
        assert!(radial > q(4) && radial < q(169) / q(16));
        assert!(z > q(103) / q(4) && z < q(27));
        assert_eq!(
            (&radial + q(9) + (z - q(103) / q(4)).pow(2)).pow(2),
            q(169) * radial / q(4)
        );
    }
    assert_eq!(walls, [-11, 8].into_iter().collect());
    let ids = edges.into_iter().collect::<Vec<_>>();
    let rotated = moved(b.clone(), 2, 17, 1);
    let next = fit(
        &rotated,
        &ids,
        Finish::Round,
        Ratio::new(5, 2).unwrap(),
        256,
    )
    .unwrap();
    assert_eq!(v.origins, next.origins);
    assert!(edit.analysis_layers(&b, 1).is_err());
    assert_eq!(before, b);
}
