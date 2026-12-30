//! A previously generated diagonal face is an active support. Build
//! the original edge, a turn onto a neighbour and an entire perimeter.
use super::*;
use solidcraft_trivariate::{
    json::Json,
    section_patches::solidcraft_columns::{Construction, FinishRoute},
};

const CASES: [[&str; 3]; 2] = [
    [
        include_str!("../regressions/edge_layers/on_bevel_join_diagonal.export.json"),
        include_str!("../regressions/edge_layers/on_bevel_join_turn.export.json"),
        include_str!("../regressions/edge_layers/on_bevel_join_ring.export.json"),
    ],
    [
        include_str!("../regressions/edge_layers/on_bevel_cut_diagonal.export.json"),
        include_str!("../regressions/edge_layers/on_bevel_cut_turn.export.json"),
        include_str!("../regressions/edge_layers/on_bevel_cut_ring.export.json"),
    ],
];

// Slice the clipped box perpendicular to its upright edges. The area
// lost at a height with setback q is linear plus quadratic in q. These
// are the integrals of q and q² for the ideal line and circle in R².
fn volume(side: usize, n: usize, kind: Finish, r: f64) -> f64 {
    let (a, b) = match kind {
        Finish::Bevel => (0.5, 1. / 3.),
        Finish::Round => (
            1. - std::f64::consts::PI / 4.,
            5. / 3. - std::f64::consts::PI / 2.,
        ),
    };
    let (u, v) = (a * r * r, b * r * r * r);
    let s = 2_f64.sqrt();
    let loss = [
        4. * s * u + v,
        (38. + 4. * (s - 1.)) * u + (s - 1.).powi(2) * v / 2.,
        (2. * (38. + 27.) - 4. * (2. - s)) * u + ((2. - s).powi(2) / 2. - 4.) * v,
    ][n];
    88. * 62. * 18. + [1., -1.][side] * ((38. * 27. - 8.) * 10. - loss)
}

fn check(body: &WideNurbsBody, expected: f64) {
    body.validate_interface_orientation().unwrap();
    body.validate_structure().unwrap();
    let actual = measured(body);
    assert!(
        (actual / expected - 1.).abs() < 1e-10,
        "{actual} vs {expected}"
    );
    assert!(body.boundary_regions.iter().any(|patch| patch
        .metadata
        .field("profile_certificate")
        .and_then(Json::text)
        == Ok("dual_plane_residual_full_strip")
        && patch
            .metadata
            .field("profile_bound_mm")
            .and_then(Json::text)
            .is_ok()));
}

#[test]
fn nested_faces_are_loaded_in_either_order() {
    for (side, row) in CASES.iter().enumerate() {
        for (n, &history) in row.iter().enumerate() {
            let input = parse(history).unwrap();
            let op = Construction::plan(&input).unwrap();
            assert_eq!(op.description().1.as_deref(), Some("1/1000000"));
            let placed = op.place().unwrap();
            assert_eq!(placed.route, FinishRoute::Layers);
            check(&placed.body, volume(side, n, Finish::Round, 1.));
        }
    }
    let h = CASES[0][0].replace("F2:+z|F3:blend(F2:-x|F2:-y)", "F3:blend(F2:-y|F2:-x)|F2:+z");
    assert_ne!(h, CASES[0][0]);
    let changed = Construction::plan(&parse(&h).unwrap())
        .unwrap()
        .build()
        .unwrap();
    check(&changed, volume(0, 0, Finish::Round, 1.));
}

#[test]
fn end_trims_and_mitres_keep_their_radius_or_setback_after_rigid_motion() {
    let mut seed = 0xceb78ab7_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for (side, row) in CASES.iter().enumerate() {
        for (n, &history) in row.iter().enumerate() {
            let (stock, edges) = super::bevel_ends::operand(history);
            for i in 0..9 {
                let scale = 1 + next() % 5;
                let source = moved(stock.clone(), scale, next() % 151 - 75, i);
                let d = 4 + next() % 13;
                let size = Ratio::new(d * scale, 16).unwrap();
                let kind = if i % 2 == 0 {
                    Finish::Round
                } else {
                    Finish::Bevel
                };
                let view = fit(&source, &edges, kind, size, 512)
                    .unwrap_or_else(|e| panic!("side={side} chain={n} i={i} size={size:?} {e}"));
                check(
                    &view.body,
                    volume(side, n, kind, d as f64 / 16.) * (scale as f64).powi(3),
                );
            }
        }
    }
}

#[test]
fn a_witness_is_no_substitute_for_ancestry_or_a_clear_land() {
    let h = CASES[1][0];
    for src in [
        h.replace("F3:blend", "F1:blend"),
        h.replace("F3:blend", "F4:blend"),
        h.replace("F3:blend(F2:-x|F2:-y)", "F3:blend(F2:-x|F2:+y)"),
        h.replace("F3:blend(F2:-x|F2:-y)", "F3:blend(F1:+x|F2:-y)"),
        h.replace("F3:blend(F2:-x|F2:-y)", "F3:blend(F2:-x|F2:-y|F2:+z)"),
        h.replace("F3:blend(F2:-x|F2:-y)", "F3:blend(F2:-x|F2:-y"),
        h.replace(
            "F3:blend(F2:-x|F2:-y)",
            "F3:blend(F1:blend(F2:-x|F2:-y)|F2:-y)",
        ),
        h.replace("1 mm", "30 mm"),
    ] {
        assert_ne!(src, h);
        let input = parse(&src).unwrap();
        let before = input.clone();
        let result = Construction::plan(&input)
            .map_err(str::to_string)
            .and_then(|op| op.place());
        assert!(result.is_err(), "{src}");
        assert_eq!(input, before);
    }
}
