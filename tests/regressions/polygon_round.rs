//! First implementation: independent angular fractions overflowed the i64
//! common gauge, and the geometric sort key permuted unchanged neighbours.
use super::*;

#[test]
fn pentagon_gauge_fits() {
    check(&[[10, 1], [5, 12], [-8, 3], [-8, -1], [5, -10]], 11, 13);
}

#[test]
fn radius_change_keeps_neighbour_identity() {
    let p = hexagon();
    let mut f = NativeFeature::compile_station("part".into(), design(&p, 8)).unwrap();
    let links = f.body().interfaces.clone();
    f.edit_station(design(&p, 9)).unwrap();
    assert_eq!(f.body().interfaces, links);
}
