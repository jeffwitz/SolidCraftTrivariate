use super::*;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    incidence::Orientation,
    json::Json,
    nurbs_body::DesignBoundaryRegion,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::WideNurbsVolume,
};
fn ratio(a: i128, b: i128) -> Ratio {
    Ratio::new(a, b).unwrap()
}
fn stepped(size: [i128; 3], turn: bool, offset: i128) -> WideNurbsBody {
    let [a, b, c] = size;
    let unit = [ratio(0, 1), ratio(1, 1)];
    let mut parents = vec![];
    let mut boundary_regions = vec![];
    let face = |i: usize, axis, upper| BoundaryRegion {
        parent_id: i.to_string(),
        axis,
        upper,
        domain: [unit, unit],
    };
    let half = ratio(1, 2);
    for i in 0..2 {
        // Reverse both planar axes on the shorter column.
        let mut controls = vec![];
        for u in 0..2 {
            for v in 0..2 {
                for w in 0..2 {
                    let (x, y, z) = if i == 0 {
                        (u * a, v * b, 2 * c * w)
                    } else {
                        ((2 - u) * a, (1 - v) * b, c * w)
                    };
                    let (x, y) = if turn { (-y, x) } else { (x, y) };
                    let g = 1_i128 << 70;
                    controls.push([(x + offset) * g, (y - offset) * g, (z + offset) * g, g]);
                }
            }
        }
        parents.push(WideNurbsVolume {
            id: i.to_string(),
            degrees: [1; 3],
            shape: [2; 3],
            knots: std::array::from_fn(|_| vec![unit[0], unit[0], unit[1], unit[1]]),
            controls,
        });
        for axis in 0..3 {
            for upper in [false, true] {
                let mut region = face(i, axis, upper);
                if axis == 0 && upper {
                    if i == 1 {
                        continue;
                    }
                    region.domain[1][0] = half;
                }
                boundary_regions.push(DesignBoundaryRegion {
                    region,
                    feature: "boundary".into(),
                    lineage: Json::Object(Default::default()),
                    metadata: Json::Object(Default::default()),
                })
            }
        }
    }
    let mut first = face(0, 0, true);
    first.domain[1][1] = half;
    let link = VolumeInterface {
        first,
        second: face(1, 0, true),
        orientation: Orientation {
            swap: false,
            flip_first: true,
            flip_second: false,
        },
    };
    WideNurbsBody {
        parents,
        boundary_regions,
        interfaces: vec![link],
        embedded_edges: vec![],
    }
}
#[test]
fn seeded_steps_in_two_frames() -> Result<()> {
    let mut seed = 101_u32;
    for _ in 0..50 {
        let size = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (scale, turn, offset) in [(1, false, 0), (3, true, -7)] {
            let dims = size.map(|l| l * scale);
            let body = stepped(dims, turn, offset);
            let data = body.to_json();
            let read = WideNurbsBody::from_json(&data)?;
            let solution = solve::run(&read, 16. * scale as f64)?;
            assert_eq!(solution.shared, 1);
            // Two layers on the taller column, one on the shorter.
            assert_eq!(solution.displacement.len(), 3 * (9 * 5 + 6 * 3));
            assert!(
                (solution.volume / (3 * dims.iter().product::<i128>()) as f64 - 1.).abs() < 1e-12
            );
            assert!(solution.audit.jump < 1e-12 && solution.audit.affine < 1e-11);
            assert_eq!(read.to_json(), data);
        }
    }
    Ok(())
}
#[test]
fn reject_tilted_columns_and_unmatched_heights() {
    let mut b = stepped([2, 4, 3], false, 0);
    for h in [0., -1., f64::NAN, f64::INFINITY, 1e-12] {
        assert!(solve::run(&b, h).is_err())
    }
    b.parents[0].controls[1][0] += 1;
    let before = b.to_json();
    assert!(solve::run(&b, 3.).is_err());
    assert_eq!(b.to_json(), before);
    b.parents[0].controls[1][0] -= 1;
    b.interfaces[0].first.domain[1][1] = ratio(1, 3);
    assert!(solve::run(&b, 3.).is_err());
    assert!(WideNurbsBody::from_json(&b.to_json()).is_err())
}

#[test]
fn cubic_seeded_partial_heights() -> Result<()> {
    let mut seed = 971u32;
    for _ in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (s, rot, o) in [(1, false, 0), (3, true, -11)] {
            let size = dims.map(|x| x * s);
            let body = stepped(size, rot, o);
            let old = body.to_json();
            let r = solve::smooth(&body, 16. * s as f64)?;
            assert_eq!(r.shared, 1);
            // One cubic cell per direction per occupied level.
            assert_eq!(r.displacement.len(), 3 * (16 * 7 + 12 * 4));
            assert!((r.volume / (3 * size.iter().product::<i128>()) as f64 - 1.).abs() < 1e-12);
            assert!(r.audit.affine < 1e-10 && r.audit.jump < 1e-12);
            assert_eq!(body.to_json(), old);
        }
    }
    Ok(())
}

#[test]
fn smooth_refusals_do_not_change_the_body() {
    let mut b = stepped([2, 4, 3], false, 0);
    for h in [0., -1., f64::NAN, f64::INFINITY, 1e-14] {
        let old = b.to_json();
        assert!(solve::smooth(&b, h).is_err());
        assert_eq!(old, b.to_json());
    }
    b.parents[0].controls[1][0] += 1;
    assert!(solve::smooth(&b, 4.).is_err());
    b.parents[0].controls[1][0] -= 1;
    b.interfaces[0].first.domain[1][1] = ratio(1, 3);
    assert!(solve::smooth(&b, 4.).is_err());
}

#[test]
fn simple_knots_reproduce_a_cubic_and_its_gradient() {
    for n in 1..=16 {
        let knots = |i: usize| i.saturating_sub(3).min(n) as f64 / n as f64;
        for i in 0..=7 * n {
            let x = i as f64 / (7 * n) as f64;
            let mut jet = [0.; 2];
            for (j, b) in cubic::basis(n, x).iter().enumerate() {
                let c = knots(j + 1) * knots(j + 2) * knots(j + 3);
                for k in 0..2 {
                    jet[k] += b[k] * c;
                }
            }
            assert!((jet[0] - x.powi(3)).abs() < 1e-12);
            assert!((jet[1] - 3. * x * x).abs() < 1e-11);
        }
    }
}

#[test]
fn refine_partial_pairs_and_reject_invalid_probes() -> Result<()> {
    let mut seed = 4984u32;
    for _ in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 7 + 1)
        });
        for (s, rot, o) in [(1, false, 0), (3, true, -11)] {
            let size = dims.map(|x| x * s);
            let b = stepped(size, rot, o);
            let old = b.to_json();
            let f = adaptive::refine(&b, 9. * s as f64)?;
            let r = &f.solution;
            assert_eq!(r.shared, 1);
            assert!(r.audit.jump < 1e-12 && r.audit.affine < 1e-11);
            assert!((r.volume / (3 * size.iter().product::<i128>()) as f64 - 1.).abs() < 1e-11);
            f.report(&b, "1", [0.2, 0.8, o as f64 + 0.5])?;
            assert!(f
                .report(&b, "1", [0.2, 0.8, (o + 2 * size[2]) as f64])
                .is_err());
            assert!(f.report(&b, "0", [1.1, 0., o as f64]).is_err());
            assert_eq!(old, b.to_json());
        }
    }
    Ok(())
}
