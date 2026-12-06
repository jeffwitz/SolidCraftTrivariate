//! Executable witness for a local cap-height parametrization.
//!
//! This is a constructor witness, not a general Coons-parent edit operator.
//! The exact symbolic orientation and injectivity argument is recorded in
//! `docs/reviews/2026-12-06-local-cap-map.md` and checked by the companion
//! `scripts/check_local_cap_map.py`.

use num_rational::BigRational as Q;
use num_traits::{One, Zero};
use solidcraft_trivariate::{
    constraint_system::Ratio,
    incidence::Orientation,
    nurbs_interface::{BoundaryRegion, InterfaceError, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

fn ratio(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

fn brick(id: &str, x0: i64, width: i64, height: i64) -> NurbsVolume {
    let mut controls = Vec::new();
    for i in 0..=1 {
        for j in 0..=1 {
            for k in 0..=1 {
                controls.push([x0 + width * i, j, height * k, 1]);
            }
        }
    }
    NurbsVolume {
        id: id.into(),
        degrees: [1, 1, 1],
        knots: std::array::from_fn(|_| {
            vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()]
        }),
        shape: [2, 2, 2],
        controls,
    }
}

/// P=(L*u,v), D=(1-u,0), sigma=1-u. On the treatment span:
/// q=1+t^2, delta=2*r*t^2/q, z_f=z0+2*r*t/q,
/// F=(L*u+(1-u)*delta, v, z0+r*t+(1-u)*(z_f-z0-r*t)).
/// The protected face u=1 has precisely the source map (L,v,H*w).
/// All controls have been multiplied by three to encode integral values.
fn localized_upper_fillet(
    source: &NurbsVolume,
    width: i64,
    height: i64,
    radius: i64,
) -> NurbsVolume {
    assert!(width > radius && height > radius && radius > 0);
    let z0 = height - radius;
    let weights = [3, 3, 4, 6];
    let offset = [0, 0, 2 * radius, 6 * radius];
    let linear_z = [3 * z0, 3 * z0 + radius, 4 * z0 + 2 * radius, 6 * height];
    let fillet_z = [3 * z0, 3 * z0 + 2 * radius, 4 * z0 + 4 * radius, 6 * height];
    let mut controls = Vec::new();
    for i in 0..=1 {
        for j in 0..=1 {
            // The first span remains exactly the original extrusion. Its
            // last row is the first row of the treatment span, stored once.
            for k in 0..3 {
                controls.push([3 * width * i, 3 * j, k * z0, 3]);
            }
            for k in 0..4 {
                controls.push([
                    width * i * weights[k] + (1 - i) * offset[k],
                    j * weights[k],
                    i * linear_z[k] + (1 - i) * fillet_z[k],
                    weights[k],
                ]);
            }
        }
    }
    let split = ratio(z0.into(), height.into());
    NurbsVolume {
        id: source.id.clone(),
        degrees: [1, 1, 3],
        knots: [
            source.knots[0].clone(),
            source.knots[1].clone(),
            [
                vec![Ratio::zero(); 4],
                vec![split; 3],
                vec![Ratio::one(); 4],
            ]
            .concat(),
        ],
        shape: [2, 2, 7],
        controls,
    }
}

fn interface(left: &NurbsVolume, right: &NurbsVolume) -> VolumeInterface {
    VolumeInterface {
        first: BoundaryRegion::whole(left, 0, true).unwrap(),
        second: BoundaryRegion::whole(right, 0, false).unwrap(),
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    }
}

#[test]
fn local_cap_map_matches_an_unchanged_neighbour_with_the_existing_comparator() {
    for (width, height) in [(3, 5), (5, 8), (7, 11)] {
        let source = brick("edited-parent", 0, width, height);
        let neighbour = brick("protected-neighbour", width, width, height);
        let untouched = neighbour.clone();
        for radius in [1, 2] {
            let edited = localized_upper_fillet(&source, width, height, radius);
            edited.validate().unwrap();
            assert_eq!(edited.id, source.id);
            assert_eq!(edited.shape, [2, 2, 7]);
            let certificate = interface(&edited, &neighbour)
                .compare(&edited, &neighbour)
                .unwrap();
            assert_eq!(certificate.compared_cells, 2);
            assert_eq!(neighbour, untouched);
            println!(
                "L={width}, H={height}, r={radius}: parent id kept; neighbour identical; \
                 interface certified on {} cells; edited controls {} -> {}; parents 2 -> 2",
                certificate.compared_cells,
                source.controls.len(),
                edited.controls.len()
            );

            // Independent analytic target values on the treated wall; the
            // circle identity for every t is proved by the symbolic script.
            for (n, d) in [(0, 1), (1, 5), (1, 2), (3, 4), (1, 1)] {
                let t = q(n, d);
                let z0 = height - radius;
                let w = ratio(((z0 * d) + radius * n).into(), (height * d).into());
                let value = edited.evaluate([Ratio::zero(), ratio(2, 5), w]).unwrap();
                let den = Q::one() + &t * &t;
                let expected_x = q(2 * radius, 1) * &t * &t / &den;
                let expected_z = q(z0, 1) + q(2 * radius, 1) * &t / den;
                assert_eq!(value.point, [expected_x, q(2, 5), expected_z]);
                let dx = &value.point[0] - q(radius, 1);
                let dz = &value.point[2] - q(z0, 1);
                assert_eq!(&dx * &dx + &dz * &dz, q(radius * radius, 1));
            }
        }
    }
}

#[test]
fn a_global_rational_height_change_really_changes_the_interface_map() {
    let (width, height, radius) = (3, 5, 1);
    let source = brick("edited-parent", 0, width, height);
    let neighbour = brick("protected-neighbour", width, width, height);
    let mut global_height = localized_upper_fillet(&source, width, height, radius);
    let z0 = height - radius;
    let fillet_z = [3 * z0, 3 * z0 + 2 * radius, 4 * z0 + 4 * radius, 6 * height];
    // Apply the rational height profile also at the protected face, as the
    // current global-height construction does. This is not a gauge change.
    for j in 0..2 {
        for k in 0..4 {
            global_height.controls[(2 + j) * 7 + 3 + k][2] = fillet_z[k];
        }
    }
    assert!(matches!(
        interface(&global_height, &neighbour).compare(&global_height, &neighbour),
        Err(InterfaceError::TraceMismatch { .. })
    ));
    let at = [
        Ratio::one(),
        ratio(1, 2),
        ratio((2 * height - radius).into(), (2 * height).into()),
    ];
    let a = global_height.evaluate(at).unwrap();
    let b = neighbour.evaluate([Ratio::zero(), at[1], at[2]]).unwrap();
    assert_eq!(&a.point[2] - &b.point[2], q(3 * radius, 10));
    assert!((&a.point[2] - &b.point[2]) > Q::zero());
}
