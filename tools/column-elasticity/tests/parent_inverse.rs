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
