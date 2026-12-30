//! A manufactured 3D solution with a non-affine displacement.
//! Independent of STEP sampling and of the CAD constructor.
//! Use one tensor Bezier solid. Elevate selected axes without changing
//! the domain. Optional homogeneous weights change the x parameter only.
use crate::parents::{solve_prescribed, Load, Study};
use solidcraft_trivariate::{
    constraint_system::Ratio,
    json::Json,
    nurbs_body::{DesignBoundaryRegion, WideNurbsBody},
    nurbs_interface::BoundaryRegion,
    nurbs_volume::WideNurbsVolume,
};
const SIDES: [i128; 3] = [36, 27, 42];
const YOUNG: f64 = 70000.;
const PRESSURE: f64 = 1.2;
const FORCE_PER_VOLUME: f64 = 0.05;
fn volume(degrees: [usize; 3], rational: bool) -> WideNurbsBody {
    let unit = [Ratio::new(0, 1).unwrap(), Ratio::new(1, 1).unwrap()];
    let mut v = WideNurbsVolume {
        id: "body".into(),
        degrees: [1; 3],
        shape: [2; 3],
        knots: std::array::from_fn(|_| vec![unit[0], unit[0], unit[1], unit[1]]),
        controls: (0..8)
            .map(|pos| {
                let [x, y, z] = SIDES;
                let w = if rational { 2 + (pos >> 2) } else { 1 };
                [
                    (pos >> 2) * x * w,
                    ((pos >> 1) & 1) * y * w,
                    (pos & 1) * z * w,
                    w,
                ]
            })
            .collect(),
    };
    for (a, d) in degrees.into_iter().enumerate() {
        v = v.elevate_degree(a, d).unwrap();
    }
    WideNurbsBody {
        parents: vec![v],
        interfaces: vec![],
        embedded_edges: vec![],
        boundary_regions: (0..6)
            .map(|i| DesignBoundaryRegion {
                feature: format!("plane-{i}"),
                lineage: Json::Object(Default::default()),
                metadata: Json::Object(Default::default()),
                region: BoundaryRegion {
                    parent_id: "body".into(),
                    domain: [unit, unit],
                    axis: i / 2,
                    upper: i % 2 == 1,
                },
            })
            .collect(),
    }
}

/// With zero Poisson ratio only sigma_zz is nonzero. Its magnitude
/// decreases linearly from p + rho H at the support to p at the loaded
/// end. Integrating once gives the displacement. Integrating its square
/// divided by twice Young's modulus gives the stored energy.
fn check(ds: [usize; 3], rational: bool) -> crate::Result<()> {
    let b = volume(ds, rational);
    let [l, w, h] = SIDES.map(|s| s as f64);
    let a = l * w;
    let r = PRESSURE + FORCE_PER_VOLUME * h;
    let exact = (r.powi(2) + r * PRESSURE + PRESSURE.powi(2)) * a * h / (6. * YOUNG);
    let uz = |z: f64| -(r - FORCE_PER_VOLUME * z * 0.5) * z / YOUNG;
    let p = Study {
        fixed: vec![[4].into()],
        loads: vec![([5].into(), Load::Pressure(PRESSURE))],
        body_force: [0., 0., -FORCE_PER_VOLUME],
        young: YOUNG,
        poisson: 0.,
        spacing: 2. * h,
        depth: 0,
        order: 8,
    };
    let f = solve_prescribed(&b, &p, &[[Some(0.); 3]])?;
    let peak = f.exterior_displacement()?;
    let mut stress = 0_f64;
    let mut displacement = 0_f64;
    for i in 0..=6 {
        for j in 0..=6 {
            for k in 0..=6 {
                let at = [i, j, k].map(|i| i as f64 / 6.);
                let s = f.sample(0, at)?;
                let z = at[2] * h;
                for m in 0..3 {
                    let u = if m == 2 { uz(z) } else { 0. };
                    displacement = displacement.max((s.displacement[m] - u).abs() / uz(h).abs());
                    for n in 0..3 {
                        let target = if m == 2 && n == 2 {
                            -r + FORCE_PER_VOLUME * z
                        } else {
                            0.
                        };
                        stress = stress.max((s.stress[m][n] - target).abs() / r);
                    }
                }
            }
        }
    }
    let errors = [
        (f.volume / (a * h) - 1.).abs(),
        (f.energy / exact - 1.).abs(),
        (f.reaction[2] / (a * r) - 1.).abs(),
        displacement,
        stress,
        (peak.value / uz(h).abs() - 1.).abs(),
    ];
    assert_eq!(f.spans, 1);
    assert_eq!(f.degrees(), &[ds]);
    assert_eq!(f.quadrature_orders(), &[9]);
    assert!(
        peak.complete() && errors.iter().all(|e| *e < 1.0e-7),
        "{ds:?} rational x={rational}: {errors:?}"
    );
    Ok(())
}

#[test]
fn parent_degree_eight_in_three_directions_under_body_force() -> crate::Result<()> {
    for axes in [[8, 3, 3], [8, 8, 3], [8; 3]] {
        for rational in [false, true] {
            check(axes, rational)?;
        }
    }
    Ok(())
}
