//! Independent uniaxial solution on loaded sheets, including reversed
//! axes, partial interfaces and three ways to prescribe the same load.
use super::{pair, pressure};
use crate::parents::{solve_prescribed, solve_targeted, Grading, Load, Study};
use crate::Result;

#[test]
fn parent_surface_load_sheets_are_invariant() -> Result<()> {
    let mut seed = 0x726f_7574_u32;
    for n in 0..50 {
        let dims: [i128; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed % 9 + 2)
        });
        let swap = n % 2 == 0;
        for (scale, turn, offset) in [(1, false, 0), (3, true, -17)] {
            let d = dims.map(|s| s * scale);
            let b = pair(d, turn, offset, swap, n % 3 == 0);
            let before = b.to_json();
            let p = pressure(&b, swap, 30. * scale as f64);
            let [x, y, z] = d.map(|s| s as f64);
            let area = 3. * x * z;
            let act = usize::from(!turn);
            let mut traction = [0.; 3];
            traction[act] = if turn { p.pressure } else { -p.pressure };
            let load = match n % 3 {
                0 => Load::Pressure(p.pressure),
                1 => Load::Traction(traction),
                _ => Load::Force(traction.map(|v| v * area)),
            };
            let study = Study {
                fixed: vec![p.fixed],
                loads: vec![(p.loaded, load)],
                body_force: [0.; 3],
                young: p.young,
                poisson: p.poisson,
                spacing: p.spacing,
                order: p.order,
                depth: 1 + usize::from(n < 2),
            };
            let field = solve_targeted(&b, &study, &[[Some(0.); 3]], Grading::SurfaceLoads)?;
            let norm = area * p.pressure;
            assert!((field.reaction[act] + area * traction[act]).abs() < 1e-8 * norm);
            let work = norm * y * p.pressure / p.young;
            assert!((2. * field.energy / work - 1.).abs() < 1e-9);
            assert!(field.knots()[0][1].contains(&0.5));
            assert_eq!(field.knots()[0][1].contains(&0.75), study.depth == 2);
            assert!(!field.knots()[0][1].contains(&0.25));
            for parent in 0..2 {
                let s = field.sample(parent, [0.53, 0.41, 0.39])?;
                assert!((s.stress[act][act] / p.pressure + 1.).abs() < 1e-8);
            }
            assert_eq!(before, b.to_json());
        }
    }
    Ok(())
}

#[test]
fn parent_surface_load_grading_needs_a_load_and_preserves_partial_supports() -> Result<()> {
    use crate::host::split_windows;
    use solidcraft_trivariate::constraint_system::Ratio;
    let mut b = pair([3, 5, 4], false, 0, true, false);
    let p = pressure(&b, true, 30.);
    let side = *p.fixed.first().unwrap();
    let center = Ratio::new(1, 2)?;
    split_windows(&mut b, [((side, 0), vec![center])].into())?;
    let before = b.to_json();
    let bc = [[Some(0.); 3]];
    let mut study = Study {
        fixed: vec![[side].into()],
        loads: vec![],
        body_force: [0., 0., 1.],
        young: p.young,
        poisson: p.poisson,
        spacing: p.spacing,
        order: p.order,
        depth: 2,
    };
    let run = |study: &Study| solve_targeted(&b, study, &bc, Grading::SurfaceLoads);
    assert!(run(&study).is_err());
    let load = pressure(&b, true, 30.).loaded;
    study.loads.push((load, Load::Pressure(1.)));
    study.body_force = [0.; 3];
    study.depth = 0;
    assert!(run(&study).is_err());
    let baseline = solve_prescribed(&b, &study, &bc)?;
    study.depth = 2;
    let refined = run(&study)?;
    let parent = &b.boundary_regions[side].region.parent_id;
    let id = b.parents.iter().position(|v| &v.id == parent).unwrap();
    assert_eq!(
        refined.knots()[id][0].iter().filter(|x| **x == 0.5).count(),
        3
    );
    assert!(refined.energy > baseline.energy);
    assert!((refined.reaction[1] - 36.).abs() < 1e-8);
    assert_eq!(before, b.to_json());
    Ok(())
}
