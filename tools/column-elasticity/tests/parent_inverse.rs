//! Inversion oracles use the drawn cylinder and its quarter torus. Neither
//! sampling the rendered triangles nor sampling the volume builds this input.
use column_elasticity::parents::Geometry;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    constraint_system::Ratio, json::parse, section_patches::solidcraft_columns::Construction,
};

#[test]
fn wall_and_torus_queries_across_orientations() -> Result<(), Box<dyn std::error::Error>> {
    let source = include_str!(
        "../../../tests/regressions/edge_layers/x_percage_horizontal_bord_R1.export.json"
    );
    let body = Construction::plan(&parse(source)?)?.build()?;
    let mut state = 0x8791cc87u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(state >> 32)
    };
    for trial in 0..50 {
        let scale = 1 + next() % 5;
        let shift: [i128; 3] = std::array::from_fn(|_| next() % 101 - 50);
        let mut b = body.clone();
        let rotated = |i| (i + trial) % 3;
        for p in &mut b.parents {
            for h in &mut p.controls {
                let initial = *h;
                for i in 0..3 {
                    h[i] = initial[rotated(i)] * scale + shift[i] * initial[3];
                }
            }
        }
        let g = Geometry::new(&b, 4)?;
        let scale = scale as f64;
        let world = |v: [f64; 3]| std::array::from_fn(|i| v[rotated(i)] * scale + shift[i] as f64);
        let reach = 1e-8 * scale;
        for k in 0..48 {
            let angle = std::f64::consts::TAU * (k as f64 + (next() as f64) / 4294967296.) / 48.;
            let t = std::f64::consts::FRAC_PI_2 * (next() as f64) / 4294967296.;
            let wall = |r: f64, y: f64| world([30. + r * angle.cos(), y, 15. + r * angle.sin()]);
            let y = 1. + 39. * (next() as f64) / 4294967296.;
            for x in [wall(6., y), wall(7. - t.cos(), 1. - t.sin())] {
                let (id, uvw) = g
                    .locate(x, reach)
                    .unwrap_or_else(|| panic!("miss {trial} {x:?}"));
                assert!(uvw.iter().all(|u| (0.0..=1.0).contains(u)));
                if k == 0 {
                    // Re-evaluate the reported address using rational parent arithmetic.
                    let d = 1i128 << 50;
                    let at = uvw.map(|a| Ratio::new((a * d as f64).round() as i128, d).unwrap());
                    let witness = b.parents[id].evaluate(at).unwrap().point;
                    for i in 0..3 {
                        assert!((x[i] - witness[i].to_f64().unwrap()).abs() <= reach);
                    }
                }
            }
            assert!(g.locate(wall(6. - 2. * reach / scale, y), reach).is_none());
        }
        for r in [-1., f64::NAN, f64::INFINITY] {
            assert!(g.locate(world([36., 10., 15.]), r).is_none());
        }
        assert!(g.locate([f64::NAN; 3], reach).is_none());
    }
    Ok(())
}

/// A chord of a concave design surface can be wholly in the cut. For a
/// cylinder the distance from that chord to the material is known without
/// reading a native volume or any tessellation. Test both sides of that
/// distance and independently evaluate the returned address.
#[test]
fn tangent_projection_obeys_the_physical_hole_distance() -> Result<(), Box<dyn std::error::Error>> {
    let sections = [
        include_str!("../../../tests/regressions/edge_layers/poche_et_trou_R1.export.json"),
        include_str!("../../../tests/regressions/edge_layers/annulus_fillet_4.export.json"),
    ];
    let mut seed = 0x9e3779b9_u64;
    let mut unit = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as f64 / 4294967296.
    };
    for (shape, source) in sections.into_iter().enumerate() {
        let body = Construction::plan(&parse(source)?)?.build()?;
        for trial in 0..50 {
            let rotate = |i: usize| (i + trial) % 3;
            let shift: [i128; 3] = std::array::from_fn(|_| (100. * unit()) as i128 - 50);
            let scale = 1 + (trial as i128) % 5;
            let mut placed = body.clone();
            for p in &mut placed.parents {
                for h in &mut p.controls {
                    let v = *h;
                    *h = std::array::from_fn(|a| {
                        if a == 3 {
                            v[a]
                        } else {
                            v[rotate(a)] * scale + shift[a] * v[3]
                        }
                    });
                }
            }
            let g = Geometry::new(&placed, 4)?;
            let gap = 0.001 + unit() * 0.0014;
            let angle = 0.03 + 0.05 * unit();
            let site = if shape == 0 {
                [
                    59. + (1. - gap) * angle.sin(),
                    16.5 + 17. * unit(),
                    5. - (1. - gap) * angle.cos(),
                ]
            } else {
                let t = unit() * std::f64::consts::TAU;
                let x = if trial % 2 == 0 { -31. } else { -4. };
                [
                    x + (3. - gap) * t.cos(),
                    -1. + (3. - gap) * t.sin(),
                    -8.05 - 0.15 * unit(),
                ]
            };
            let scale = scale as f64;
            let x = std::array::from_fn(|a| site[rotate(a)] * scale + shift[a] as f64);
            let reach = scale * (gap + 1e-8);
            let (id, uvw) = g
                .locate(x, reach)
                .unwrap_or_else(|| panic!("shape={shape} trial={trial} point={x:?}"));
            assert!(uvw.iter().all(|u| (0.0..=1.0).contains(u)));
            let d = 1i128 << 50;
            let at = uvw.map(|u| Ratio::new((u * d as f64).round() as i128, d).unwrap());
            let witness = placed.parents[id].evaluate(at).unwrap().point;
            let distance = (0..3)
                .map(|i| (x[i] - witness[i].to_f64().unwrap()).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!((distance / scale - gap).abs() <= 1.01e-8);
            assert!(g.locate(x, scale * (gap - 1e-8)).is_none());
        }
    }
    Ok(())
}
