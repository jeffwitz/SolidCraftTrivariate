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
    let spec = Spec {
        id: "marking-angle".into(),
        outline: Outline::L,
        unit: 1,
        height: 11,
        holes: vec![Hole::Circle, Hole::Tilted],
        pocket: None,
    };
    let mut feature = NativeFeature::new(spec.id.clone(), corpus::recipe(&spec)).unwrap();
    let radius_mm = RationalMeasure {
        numerator: 7,
        denominator: 10,
    };
    feature
        .cap_edit("hole0", true, EdgeOperation::Fillet { radius_mm })
        .unwrap();
    println!("{}", feature.to_json());
}
