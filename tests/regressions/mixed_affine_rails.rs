//! Straight oblique rails on a direct cut used to bow at the two inner
//! controls. The second development pair missed its analytic volume
//! even before applying any grid quadrature (see mixed-physical.md).

use super::*;
use solidcraft_trivariate::section_patches::mixed_sweep::direct::plan;

#[test]
fn oblique_rails_preserve_exact_diamond_volume() {
    for (scale, rotate, shift) in [(2, false, -38), (1, true, 29), (3, false, 5)] {
        let (base, cut, expected) = fixture(0x46f2_aad1, scale, rotate, shift, false);
        let bare = plan(&base, &cut, None).unwrap();
        assert_eq!(bare.volume, expected);
        assert!(bare.volume_pi.is_zero());
        let fillet = plan(&base, &cut, Some(q(scale))).unwrap();
        let cube = q(scale.pow(3));
        assert_eq!(fillet.volume, expected - q(460) * &cube / q(3));
        assert_eq!(fillet.volume_pi, q(38) * cube);
    }
}
