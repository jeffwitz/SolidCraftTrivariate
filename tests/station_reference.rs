#[path = "references/stations/mod.rs"]
mod data;
use data::oracle::*;
#[test]
fn check_independent_controls_on_existing_prism() {
    assert_eq!(data::sections(None).len(), 288);
    let p = &data::profiles(42)[0];
    let j = p.recipe();
    let body = solidcraft_trivariate::section_patches::native_body_rings(&j).unwrap();
    let m = integrate(&body, Some(&j)).unwrap();
    assert!(close(m[0], area(&j) * p.height as f64));
    assert!(compare(
        m,
        [p.area() * p.height as f64, 0., 0., p.height as f64 / 2.]
    ));
    assert_eq!(data::lofts(42, false).len(), 50);
    assert_eq!(data::paths(42, true).len(), 50);
}
#[test]
fn controls_for_closed_turn_and_bends() {
    let mut p = data::profiles(7)[0].clone();
    p.quarters = 4;
    let b = solidcraft_trivariate::revolution::revolve(
        &p.recipe(),
        1,
        num_rational::BigRational::from_integer((-p.offset).into()),
        360,
    )
    .unwrap()
    .0;
    let m = checked_moments(&b, false, |xyz| turned(&p, xyz)).unwrap();
    assert!(close(m[0], revolution(&p)));
    let d = p.a as f64;
    let path = [(40, 40, 1, 1)];
    assert!(swept(&p, &path, [40., 0., 80.]));
    assert!(!swept(&p, &path, [d + 0.001, 0., 20.]));
}
