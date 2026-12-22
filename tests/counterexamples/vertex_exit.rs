use super::*;
#[test]
fn reject_grazing_and_incomplete_hits_without_mutation() {
    let valid = round().spatial(BASE, CUBE, CENTRAL.map(q)).unwrap();
    let before = valid.body().to_json().to_string();
    // The horizontal coordinate of the projected vertex is at the
    // left extremum of the radius-11 circle, then just outside it.
    for v in [
        [-19, -30, 60],
        [-18, -30, 60],
        [0, 0, 2],
        [0, 1, 2],
        [-1, 1, 0],
        [-1, 1, -2],
        [1, 2, 1],
    ] {
        assert!(round().spatial(BASE, CUBE, v.map(q)).is_err());
    }
    let mut broken = freeform();
    broken.arcs[0].controls[0][0] += 1;
    assert!(broken.spatial(BASE, CUBE, CENTRAL.map(q)).is_err());
    assert!(freeform()
        .spatial(BASE, [0, 60, 60], CENTRAL.map(q))
        .is_err());
    assert_eq!(before, valid.body().to_json().to_string());
}
