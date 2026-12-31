//! Analytic hydrostatic solution with symmetry planes, including the
//! coefficients and the tensor near each excluded isolated point.
use super::*;
use solidcraft_trivariate::{json::parse, section_patches::solidcraft_columns::Construction};

const DRAWINGS: [&str; 2] = [
    include_str!("../../../../../tests/regressions/edge_layers/g_nervure_pied_R1.export.json"),
    include_str!(
        "../../../../../tests/regressions/edge_layers/y_marche_aretes_verticales_R3.export.json"
    ),
];

fn source(text: &str) -> Result<WideNurbsBody> {
    Ok(Construction::plan(&parse(text)?)?.build()?)
}

fn pressure_on_free_faces(body: &WideNurbsBody) -> Study {
    let mut fixed = vec![BTreeSet::new(); 3];
    let mut skin = BTreeSet::new();
    for (i, w) in body.boundary_regions.iter().enumerate() {
        let r = &w.region;
        let p = body.parents.iter().find(|p| p.id == r.parent_id).unwrap();
        let k = if r.upper { p.shape[r.axis] - 1 } else { 0 };
        let on = (0..3).find(|&axis| {
            coordinates(p.shape)
                .zip(&p.controls)
                .filter(|(at, _)| at[r.axis] == k)
                .all(|(_, h)| h[axis] == 0)
        });
        if let Some(axis) = on {
            fixed[axis].insert(i);
        } else {
            skin.insert(i);
        }
    }
    assert!(fixed.iter().all(|v| !v.is_empty()) && !skin.is_empty());
    Study {
        fixed,
        loads: vec![(skin, Load::Pressure(1.))],
        body_force: [0.; 3],
        young: 70000.,
        poisson: 0.33,
        spacing: 30.,
        depth: 0,
        order: 8,
    }
}

#[test]
fn parent_vertex_quadrature_recovers_hydrostatic_stress() -> Result<()> {
    for input in DRAWINGS {
        let body = source(input)?;
        let p = pressure_on_free_faces(&body);
        let bc: [Prescription; 3] =
            std::array::from_fn(|i| std::array::from_fn(|j| (i == j).then_some(0.)));
        let f = solve_prescribed(&body, &p, &bc)?;
        let strain = -(1. - 2. * p.poisson) / p.young;
        let expected = -1.5 * strain * f.volume;
        assert!((f.energy / expected - 1.).abs() < 1e-9);
        let mut max_u = 0f64;
        let mut err = 0f64;
        for (net, solution) in f.geometry().iter().zip(f.coefficients()) {
            for (x, u) in net.iter().zip(solution) {
                for i in 0..3 {
                    max_u = max_u.max((strain * x[i]).abs());
                    err = err.max((u[i] - strain * x[i]).abs());
                }
            }
        }
        assert!(err / max_u < 1e-7, "{err}/{max_u}");
        assert!(!f.singular_vertices.is_empty());
        let geo = Geometry::new(&body, p.order)?;
        for &(parent, corner) in &f.singular_vertices {
            assert!(f.sample(parent, corner).is_err());
            let (x, u) = f.position_and_displacement(parent, corner)?;
            for d in 0..3 {
                assert!((u[d] - strain * x[d]).abs() < 1e-7 * max_u);
            }
            // A host reads metres and converts back to millimetres. It must
            // not acquire a stress by taking the last regular Newton iterate.
            for probe in [x, x.map(|a| (a * 0.001) / 0.001)] {
                let (id, uv) = geo.locate(probe, 1e-7).expect("physical vertex");
                assert!(f.singular_vertices.contains(&(id, uv)));
                assert!(f.sample(id, uv).is_err());
            }
            for mask in 1..8 {
                for h in [0.125, 0.015625] {
                    let uvw = std::array::from_fn(|j| {
                        if mask & (1 << j) == 0 {
                            corner[j]
                        } else {
                            corner[j] + (1. - 2. * corner[j]) * h
                        }
                    });
                    let s = f.sample(parent, uvw)?;
                    assert_eq!(geo.singular_address(s.position, 1.), None);
                    for (i, row) in s.stress.iter().enumerate() {
                        for (j, &x) in row.iter().enumerate() {
                            let e = if i == j { x + 1. } else { x };
                            assert!(e.abs() < 1e-6, "{parent} {uvw:?} {i} {j} {x}");
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn vertex_integration_is_local_and_pose_independent() -> Result<()> {
    let originals = DRAWINGS
        .into_iter()
        .map(source)
        .collect::<Result<Vec<_>>>()?;
    let mut seed = 0x94cc5a6e_u64;
    let mut rand = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for trial in 0..50 {
        let mut b = originals[trial % 2].clone();
        let scale = 1 + rand() % 5;
        let shift: [i128; 3] = std::array::from_fn(|_| rand() % 101 - 50);
        for p in &mut b.parents {
            for h in &mut p.controls {
                let [x, y, z, w] = *h;
                let v = [x, y, z];
                for j in 0..3 {
                    h[j] = scale * v[(j + trial) % 3] + shift[j] * w;
                }
            }
        }
        let requested = 8 + trial % 5;
        let (orders, contacts) = integration_rules(&b, requested)?;
        assert!(contacts.rails.is_empty());
        let corners = contacts.vertices;
        assert_eq!(corners.len(), 2);
        let ids: BTreeSet<_> = corners.iter().map(|z| &z.parent).collect();
        let mut observed = BTreeSet::new();
        for (p, actual) in b.parents.iter().zip(orders) {
            let mut min = requested;
            for j in &b.interfaces {
                if (&j.first.parent_id == &p.id && ids.contains(&j.second.parent_id))
                    || (&j.second.parent_id == &p.id && ids.contains(&j.first.parent_id))
                {
                    min = min.max(10);
                }
            }
            if ids.contains(&p.id) {
                min = 12;
            }
            assert_eq!(actual, min);
            observed.insert(actual);
        }
        if requested == 8 {
            assert_eq!(observed, BTreeSet::from([8, 10, 12]));
        }
        assert!(integration_rules(&b, 0).is_err());
    }
    Ok(())
}
