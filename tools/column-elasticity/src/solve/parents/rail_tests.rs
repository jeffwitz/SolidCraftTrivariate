//! Independently known displacement, energy and stress for a non-affine
//! uniaxial load. The pressure and the gravity vector share the sweep axis.
use super::{solve_study, Geometry, Load, Study};
use solidcraft_trivariate::nurbs_body::WideNurbsBody;
#[path = "../../../../../tests/references/tangent_strip.rs"]
mod reference;
use std::collections::BTreeSet;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn check(body: &WideNurbsBody, h: f64, volume: f64, order: usize) -> Result<()> {
    let pick = |top| {
        body.boundary_regions
            .iter()
            .enumerate()
            .filter_map(|(i, f)| (f.region.axis == 2 && f.region.upper == top).then_some(i))
            .collect::<BTreeSet<_>>()
    };
    let p = Study {
        fixed: vec![pick(false)],
        loads: vec![(pick(true), Load::Pressure(1.))],
        body_force: [0., 0., -1. / h],
        young: 70000.,
        poisson: 0.,
        spacing: 100.,
        depth: 0,
        order,
    };
    let f = solve_study(body, &p)?;
    let geo = Geometry::new(body, order)?;
    let target = volume * 7. / (6. * p.young);
    let axial = |z: f64| z * (z / (2. * h) - 2.) / p.young;
    let mut error = 0.0_f64;
    let mut jump = 0.0_f64;
    let mut probes = 0usize;
    assert!(!f.singular_rails.is_empty());
    for &(id, [a, b]) in &f.singular_rails {
        let k = (0..3).find(|&j| a[j] != b[j]).unwrap();
        for t in [0., 0.25, 0.5, 1.] {
            let at = std::array::from_fn(|j| a[j] + t * (b[j] - a[j]));
            assert!(f.sample(id, at).is_err());
            let (x, u) = f.position_and_displacement(id, at)?;
            error = error.max((u[2] - axial(x[2])).abs() / axial(h).abs());
            for target in [x, x.map(|v| v * 1e-3 / 1e-3)] {
                let (j, uv) = geo.locate(target, 1e-7).expect("rail address");
                assert!(
                    f.singular(j, uv),
                    "false stress at {target:?} parent {j} uv {uv:?}"
                );
            }
            for level in [0.0625, 0.001, 0.00001] {
                for mask in [1, 2, 3] {
                    let mut near = at;
                    for l in 0..2 {
                        if mask & (1 << l) == 0 {
                            continue;
                        }
                        let i = (k + l + 1) % 3;
                        near[i] += level * (1. - 2. * at[i]);
                    }
                    let s = f.sample(id, near)?;
                    if level >= 0.001 {
                        assert!(geo.singular_address(s.position, 1.).is_none())
                    }
                    for i in 0..3 {
                        for j in 0..3 {
                            let expected = if i == 2 && j == 2 {
                                s.position[2] / h - 2.
                            } else {
                                0.
                            };
                            jump = jump.max((s.stress[i][j] - expected).abs());
                        }
                    }
                    probes += 1;
                }
            }
        }
    }
    println!("n={order} free={} spans={} stations={} probes={probes} vol={:.3e} energy={:.3e} erru={:.3e} stress={:.3e} force={:.3e}",f.free,f.spans,f.singular_rails.len(),f.volume/volume-1.,f.energy/target-1.,error,jump,f.reaction[2]/(2.*volume/h)-1.);
    assert!((f.volume / volume - 1.).abs() < 1e-8);
    assert!((f.energy / target - 1.).abs() < 1e-7);
    assert!((f.reaction[2] / (2. * volume / h) - 1.).abs() < 1e-8);
    assert!(error < 1e-7 && jump < 1e-4);
    Ok(())
}

#[test]
fn pressure_and_body_force_on_an_extruded_contact() -> Result<()> {
    for (length, r, h) in [(43, 9, 12), (37, 6, 9)] {
        let volume =
            (length as f64 * r as f64 - std::f64::consts::FRAC_PI_4 * (r * r) as f64) * h as f64;
        let body = reference::wedge(length, r, h);
        for order in [6, 12] {
            check(&body, h as f64, volume, order)?;
        }
    }
    Ok(())
}

#[test]
fn transverse_work_stabilizes_with_sector_quadrature() -> Result<()> {
    // The transverse load excites modes with a nonconstant numerator at the
    // collapsed corner. Change only quadrature, retaining the same space.
    let body = reference::wedge(43, 9, 12);
    let at = |axis, upper| {
        body.boundary_regions
            .iter()
            .enumerate()
            .filter_map(|(i, f)| (f.region.axis == axis && f.region.upper == upper).then_some(i))
            .collect()
    };
    let mut work = vec![];
    for order in [6, 10, 12] {
        let p = Study {
            fixed: vec![at(1, false)],
            loads: vec![(at(0, true), Load::Pressure(1.))],
            body_force: [0.; 3],
            young: 70000.,
            poisson: 0.3,
            spacing: 100.,
            depth: 0,
            order,
        };
        let f = solve_study(&body, &p)?;
        assert_eq!(f.quadrature_orders(), [(2 * order).max(16)]);
        assert_eq!(f.singular_rails.len(), 1);
        assert!(f.energy > 0. && f.energy.is_finite());
        for i in 0..3 {
            assert!((f.applied[i] + f.reaction[i]).abs() < 1e-6);
        }
        work.push(f.energy);
    }
    println!("fixed space work {work:?}");
    assert!((work[0] / work[2] - 1.).abs() < 1e-6);
    assert!((work[1] / work[2] - 1.).abs() < 1e-7);
    Ok(())
}
