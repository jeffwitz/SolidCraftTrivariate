//! Export exact planar homogeneous Bernstein controls for independent readback.
#[path = "../tests/references/concentric_input.rs"]
mod fixture;
use solidcraft_trivariate::edge_ops::{concentric::concentric_fronts, RationalMeasure};
fn main() {
    let d = [1, 3, 5, 7, 9].map(|numerator| RationalMeasure {
        numerator,
        denominator: 5,
    });
    let family = concentric_fronts(&fixture::section(), &d, &[]).expect("section front refused");
    eprintln!("{}; bound {} mm", family.method, family.error_mm);
    println!("distance_mm,arc,control,xw,zw,w");
    for front in family.fronts {
        let d = front.distance_mm;
        for (i, p) in front.arcs.iter().enumerate() {
            for (j, [x, z, w]) in p.iter().enumerate() {
                println!("{}/{},{i},{j},{x},{z},{w}", d.numerator, d.denominator);
            }
        }
    }
}
