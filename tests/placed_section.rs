//! An axial placement must translate every homogeneous control, including
//! those around holes. Geometry and parameterization are checked separately.
use solidcraft_trivariate::section_patches::{
    native_body_rings, placed_section, section_recipe_from_spans,
};

#[test]
fn signed_placement_preserves_every_control_and_interface() {
    let mut seed = 0x7adb_6537_u32;
    for case in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let x = f64::from(seed % 41) - 20.;
        let y = f64::from((seed >> 8) % 31) - 15.;
        let side = f64::from(1 + seed % 9);
        let mut spans = Vec::new();
        let mut ids = Vec::new();
        for (i, (lo, hi)) in [(0., 4.), (1., 2.)].into_iter().enumerate() {
            if i == 1 && case % 2 == 0 {
                break;
            }
            let points = [(lo, lo), (hi, lo), (hi, hi), (lo, hi)].map(|(a, b)| {
                let (u, v) = if case % 3 == 0 { (-b, a) } else { (a, b) };
                [x + side * u, y + side * v, 1.]
            });
            for k in 0..4 {
                spans.push(vec![points[k], points[(k + 1) % 4]]);
                ids.push(format!("edge-{i}-{k}"));
            }
        }
        let recipe = section_recipe_from_spans(&spans, &ids, side, "placed").unwrap();
        let before = native_body_rings(&recipe).unwrap();
        let dz = case - 25_i64;
        let after = placed_section(&recipe, dz as f64 / 4.).unwrap();
        assert_eq!(before.interfaces, after.interfaces);
        assert_eq!(before.boundary_regions, after.boundary_regions);
        assert_eq!(before.parents.len(), after.parents.len());
        for (a, b) in before.parents.iter().zip(after.parents) {
            assert_eq!(a.knots, b.knots);
            assert_eq!(a.shape, b.shape);
            for (p, q) in a.controls.iter().zip(b.controls) {
                for axis in 0..3 {
                    let delta = if axis == 2 { dz } else { 0 };
                    assert_eq!(4 * q[axis] * p[3], (4 * p[axis] + delta * p[3]) * q[3]);
                }
            }
        }
        if case == 0 {
            assert!(placed_section(&recipe, f64::NAN).is_err());
        }
    }
}
