//! Independent hold-out for volume quadrature and bulk selection.
//! Build with rustc against the same rlib as physical-grid-cells.
#[allow(dead_code)]
#[path = "../../../tests/references/edge_generality_corpus.rs"]
mod corpus;

use corpus::{Hole, Outline, Spec};
use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    section_patches::NativeFeature,
};

fn main() {
    let (id, outline, height, holes, fillet) = match std::env::args().nth(1).as_deref() {
        None => (
            "marking-angle",
            Outline::L,
            11,
            vec![Hole::Circle, Hole::Tilted],
            Some(("hole0", 7)),
        ),
        Some(mode @ ("u" | "u-round")) => (
            "panel-fork",
            Outline::U,
            9,
            vec![Hole::Tilted, Hole::Circle],
            (mode == "u-round").then_some(("hole1", 4)),
        ),
        _ => panic!("expected no argument for the L or u / u-round for the fork"),
    };
    let spec = Spec {
        id: id.into(),
        outline,
        unit: 1,
        height,
        holes,
        pocket: None,
    };
    let mut feature = NativeFeature::new(spec.id.clone(), corpus::recipe(&spec)).unwrap();
    if let Some((hole, tenths)) = fillet {
        let radius_mm = RationalMeasure {
            numerator: tenths,
            denominator: 10,
        };
        feature
            .cap_edit(hole, true, EdgeOperation::Fillet { radius_mm })
            .unwrap();
    }
    println!("{}", feature.to_json());
}
