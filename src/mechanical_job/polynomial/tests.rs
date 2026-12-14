use super::*;
use crate::{
    bracket::BracketBlock,
    incidence::Orientation,
    json::parse,
    nurbs_body::DesignBoundaryRegion,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

fn side(id: &str, axis: usize, upper: bool) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: id.into(),
        axis,
        upper,
        domain: [[Ratio::zero(), Ratio::one()]; 2],
    }
}

// Two joined prisms. Rotating the second parameter frame about its longitudinal
// axis exercises all oriented square traces without changing the physical box.
fn box_pair(seed: u32) -> (NurbsBody, Json, f64, Vector) {
    let mut rng = seed;
    let mut pick = |n: i64| {
        rng = rng.wrapping_mul(1664525).wrapping_add(1013904223);
        i64::from(rng) % n
    };
    let size = [pick(5) + 1, pick(6) + 2, pick(4) + 1];
    let origin = [pick(41) - 20, pick(29) - 14, pick(67) - 33];
    let shift = pick(3) as usize;
    let turn = seed % 4;
    let perm = |p: [i64; 3]| [0, 1, 2].map(|a| origin[a] + p[(a + shift) % 3]);
    let parents = (0..2)
        .map(|p| {
            let controls = (0..8)
                .map(|i| {
                    let (j, k) = ((i / 2) % 2, i % 2);
                    let (v, w) = match if p == 0 { 0 } else { turn } {
                        0 => (j, k),
                        1 => (1 - k, j),
                        2 => (1 - j, 1 - k),
                        _ => (k, 1 - j),
                    };
                    let xyz = perm([(p + i / 4) * size[0], v * size[1], w * size[2]]);
                    let gauge = 1 + p;
                    [xyz[0] * gauge, xyz[1] * gauge, xyz[2] * gauge, gauge]
                })
                .collect();
            NurbsVolume::from_bezier(&BracketBlock {
                id: format!("segment{p}"),
                degrees: [1; 3],
                controls,
            })
            .unwrap()
            .elevate_degree(0, 3 + seed as usize % 2)
            .unwrap()
            .insert_knot(0, Ratio::new(1, 3).unwrap(), 1)
            .unwrap()
        })
        .collect::<Vec<_>>();
    let orientation = Orientation {
        swap: turn % 2 != 0,
        flip_first: turn == 1 || turn == 2,
        flip_second: turn == 2 || turn == 3,
    };
    let interfaces = vec![VolumeInterface {
        first: side(&parents[0].id, 0, true),
        second: side(&parents[1].id, 0, false),
        orientation,
    }];
    let mut boundary_regions = Vec::new();
    for (p, parent) in parents.iter().enumerate() {
        for axis in 0..3 {
            for upper in [false, true] {
                if axis == 0 && upper == (p == 0) {
                    continue;
                }
                boundary_regions.push(DesignBoundaryRegion {
                    region: side(&parent.id, axis, upper),
                    feature: (if axis == 0 {
                        if upper {
                            "loaded"
                        } else {
                            "clamp"
                        }
                    } else {
                        "wall"
                    })
                    .into(),
                    lineage: Json::Null,
                    metadata: object([]),
                });
            }
        }
    }
    let body = NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: vec![],
    };
    let e = 30000. + pick(24000) as f64;
    let traction = (3 + pick(5)) as f64;
    let force = [0, 1, 2].map(|a| if (a + shift) % 3 == 0 { traction } else { 0. });
    let job=parse(&format!(r#"{{"schema":"solidcraft_mechanical_job_v1","material":{{"young_mpa":{e},"poisson":0}},"formulation":"displacement","order":3,"plan":{{"schema":"adaptive_refinement_plan_v1","max_cells":4,"max_depth":0,"steps":[]}},"supports":[{{"select":{{"feature":"clamp"}},"components":[0,1,2]}}],"loads":[{{"select":{{"feature":"loaded"}},"vector_mpa":{:?}}}]}}"#,force)).unwrap();
    let area = (size[1] * size[2]) as f64;
    let energy = (size[0] as f64) * area * traction * traction / e;
    (body, job, energy, force.map(|x| x * area))
}

#[test]
fn generated_rotated_multispan_uniaxial_traction() {
    for seed in 0..50 {
        let (body, job, energy, force) = box_pair(seed);
        body.validate_structure().unwrap();
        let data = solve(&body, &job).unwrap();
        assert_eq!(data.field("cells").unwrap().number::<usize>().unwrap(), 4);
        let got = data
            .field("strain_energy_n_mm")
            .unwrap()
            .number::<f64>()
            .unwrap();
        assert!(
            (got / energy - 1.).abs() < 1e-8,
            "seed {seed}: {got} vs {energy}"
        );
        let got = vector(data.field("reaction_force_n").unwrap()).unwrap();
        assert!(norm([0, 1, 2].map(|i| force[i] + got[i])) / norm(force) < 1e-8);
    }
}

#[test]
fn unsupported_interfaces_mounts_and_selections_refuse() {
    let (body, job, _, _) = box_pair(0);
    let mut mismatch = body.clone();
    mismatch.parents[0] = mismatch.parents[0]
        .insert_knot(1, Ratio::new(1, 2).unwrap(), 1)
        .unwrap();
    assert_eq!(
        solve(&mismatch, &job).unwrap_err(),
        "incompatible oriented polynomial Q2 trace partition"
    );
    let mut partial = body.clone();
    partial.interfaces[0].first.domain[0][1] = Ratio::new(1, 2).unwrap();
    assert_eq!(
        solve(&partial, &job).unwrap_err(),
        "polynomial C0 requires complete interface sides"
    );
    let mut partial = body.clone();
    partial
        .boundary_regions
        .iter_mut()
        .find(|r| r.feature == "loaded")
        .unwrap()
        .region
        .domain[1][1] = Ratio::new(1, 2).unwrap();
    assert!(solve(&partial, &job).is_err());
    let mut j = job.clone();
    if let Json::Object(k) = &mut j {
        k.insert("supports".into(), Json::Array(vec![]));
    }
    assert!(solve(&body, &j).is_err());
}

#[test]
fn uniform_h_refinement_refuses_over_budget_without_changing_the_body() {
    let (body, job, _, _) = box_pair(0);
    let original = body.clone();
    assert_eq!(
        solve_body(&body, &job, Some(SingularQuadrature::Auto), false, 1).unwrap_err(),
        "uniform h refinement exceeds certified cell budget"
    );
    assert_eq!(body, original);
}

#[test]
fn certified_rail_solves_generated_extrusions_under_axial_traction() {
    // X=(a*u²+b*u*v, v, h*w). The loaded area is a+b/2 before scaling.
    // With nu=0 the exact solution is an axial extension, also in polynomial Q2.
    for seed in 0..50 {
        let (_, mut job, _, _) = box_pair(seed);
        let seed = i64::from(seed);
        let a = 1 + seed % 5;
        let b = 2 * (1 + seed % 7);
        let height = 2 + seed % 3;
        let scale = 1 + seed % 4;
        let shift = (seed % 3) as usize;
        let id = "rail";
        let mut controls = Vec::new();
        for i in 0..3 {
            for j in 0..2 {
                for k in 0..2 {
                    let x = a * i64::from(i == 2) + b * i * j / 2;
                    let local = [x, j, height * k];
                    let xyz =
                        [0, 1, 2].map(|d| scale * local[(d + shift) % 3] + seed * (d as i64 - 1));
                    controls.push([xyz[0], xyz[1], xyz[2], 1]);
                }
            }
        }
        let parent = NurbsVolume::from_bezier(&BracketBlock {
            id: id.into(),
            degrees: [2, 1, 1],
            controls,
        })
        .unwrap();
        let mut regions = Vec::new();
        for axis in 0..3 {
            for upper in [false, true] {
                let feature = match (axis, upper) {
                    (2, true) => "loaded",
                    (2, false) => "clamp",
                    _ => "wall",
                };
                regions.push(DesignBoundaryRegion {
                    region: side(id, axis, upper),
                    feature: feature.into(),
                    lineage: Json::Null,
                    metadata: object([]),
                });
            }
        }
        let body = NurbsBody {
            parents: vec![parent],
            interfaces: vec![],
            boundary_regions: regions,
            embedded_edges: vec![],
        };
        let traction = 2. + (seed % 3) as f64;
        let direction = [0, 1, 2].map(|d| if (d + shift) % 3 == 2 { traction } else { 0. });
        if let Json::Object(ref mut fields) = job {
            fields.insert("order".into(), n(5));
            if let Some(Json::Object(plan)) = fields.get_mut("plan") {
                plan.insert("max_cells".into(), n(64));
            }
            fields.insert(
                "loads".into(),
                Json::Array(vec![object([
                    ("select", object([("feature", text("loaded"))])),
                    ("vector_mpa", numbers(direction)),
                ])]),
            );
        }
        let young = finite(job.field("material").unwrap().field("young_mpa").unwrap()).unwrap();
        let area = (scale * scale * (a + b / 2)) as f64;
        let energy = 0.5 * area * (scale * height) as f64 * traction.powi(2) / young;
        let original = body.clone();
        let r = solve_body(&body, &job, Some(SingularQuadrature::Auto), false, 0).unwrap();
        assert!(
            (finite(r.field("strain_energy_n_mm").unwrap()).unwrap() / energy - 1.).abs() < 1e-8
        );
        let force = vector(r.field("applied_force_n").unwrap()).unwrap();
        assert!(norm([0, 1, 2].map(|d| force[d] - area * direction[d])) < 1e-9);
        let cells = r.field("sampled_cells").unwrap().items().unwrap();
        assert_eq!(
            r.field("volume_integration_subcells")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            2
        );
        let order = r.field("q").unwrap().number::<usize>().unwrap();
        assert_eq!(
            r.field("volume_quadrature_points")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            2 * order.pow(3)
        );
        assert_eq!(cells[0].field("rails").unwrap().items().unwrap().len(), 1);

        let refined = solve_body(&body, &job, Some(SingularQuadrature::Auto), false, 1).unwrap();
        assert_eq!(
            refined
                .field("analysis_h_level")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            1
        );
        assert_eq!(
            refined.field("cells").unwrap().number::<usize>().unwrap(),
            8
        );
        assert!(
            (finite(refined.field("strain_energy_n_mm").unwrap()).unwrap() / energy - 1.).abs()
                < 1e-8
        );
        assert_eq!(body, original);
    }
}

mod hanging_trace;

#[test]
fn collapsed_pole_trace_is_single_valued_under_refinement() {
    // X=(2s,2t(s+t),2u(s+t)), det=8(s+t)(s+2t).
    let controls = (0..12)
        .map(|n| {
            let (i, j, k) = (n / 6, n / 2 % 3, n % 2);
            [2 * i, i * j + 2 * i64::from(j == 2), k * (2 * i + j), 1]
        })
        .collect();
    let parent = NurbsVolume::from_bezier(&BracketBlock {
        id: "pole".into(),
        degrees: [1, 2, 1],
        controls,
    })
    .unwrap();
    let body = NurbsBody {
        parents: vec![parent],
        interfaces: vec![],
        embedded_edges: vec![],
        boundary_regions: (0..6)
            .map(|i| DesignBoundaryRegion {
                region: side("pole", i / 2, i % 2 == 1),
                feature: "boundary".into(),
                lineage: Json::Null,
                metadata: object([]),
            })
            .collect(),
    };
    let saved = body.to_json();
    for level in 0..=1 {
        let space = space::build_certified_at_level(&body, 8, level).unwrap();
        let n = 2 * (1usize << level) + 1;
        assert_eq!(space.ndof, n.pow(3) - (n - 1));
        let mut poles = BTreeSet::new();
        for cell in &space.cells {
            if cell.rails.is_empty() {
                continue;
            }
            poles.extend(cell.dofs[..3].iter().copied());
            let (_, basis) = cell.sample([0.01, 0.02, 0.4]).unwrap();
            assert_eq!(basis.dofs.len(), 25);
            assert!((basis.values.iter().sum::<f64>() - 1.).abs() < 1e-12);
            for axis in 0..3 {
                assert!(
                    basis
                        .physical_gradients
                        .iter()
                        .map(|g| g[axis])
                        .sum::<f64>()
                        .abs()
                        < 1e-9
                );
            }
        }
        assert_eq!(poles.len(), 1);
        assert_eq!(body.to_json(), saved);
    }
}
mod paired;

#[test]
fn automatic_continuity_matches_rotated_scaled_gauged_pairs() {
    for seed in 0..50 {
        let (body, job, energy, force) = box_pair(seed);
        let result = run_body(&body, &job, Some(SingularQuadrature::Auto), false, 1, true).unwrap();
        for (key, n) in [
            ("c1_faces", 3),
            ("c1_interparent_faces", 1),
            ("independent_scalar_dofs", 54),
            ("free_dofs", 135),
        ] {
            assert_eq!(
                result.field(key).unwrap().number::<usize>().unwrap(),
                n,
                "{key} seed {seed}"
            );
        }
        assert!(
            (finite(result.field("strain_energy_n_mm").unwrap()).unwrap() / energy - 1.).abs()
                < 1e-8
        );
        let got = vector(result.field("reaction_force_n").unwrap()).unwrap();
        assert!(norm([0, 1, 2].map(|i| force[i] + got[i])) / norm(force) < 1e-8);
    }
}

#[test]
fn automatic_continuity_matches_affine_shear() {
    for seed in 0..50 {
        let (mut body, _, _, _) = box_pair(seed);
        let parent = &mut body.parents[1];
        let axis = (0..3)
            .find(|&a| parent.controls[1][a] != parent.controls[0][a])
            .unwrap();
        for (i, p) in parent.controls[4..8].iter_mut().enumerate() {
            p[axis] += (1 + (seed % 3) as i64 * (i % 2) as i64) * p[3];
        }
        let s = space::build_certified(&body, 4).unwrap();
        let plan = continuity::plan(&body, &s).unwrap();
        assert_eq!((plan.matched, plan.inter, plan.total), (3, 1, 3));
        let lift = continuity::nodal(&s, plan.lift).unwrap();
        let gradient = |cell: &Cell, point| {
            let (_, sample) = cell.sample(point).unwrap();
            let mut out = vec![[0.; 3]; lift.free_roots.len()];
            for (id, g) in sample.dofs.iter().zip(sample.physical_gradients) {
                for &(i, r) in &lift.lines[*id].terms {
                    for j in 0..3 {
                        out[i][j] += val(r) * g[j];
                    }
                }
            }
            out
        };
        let (v, w) = (0.23, 0.61);
        let (y, z) = match seed % 4 {
            0 => (v, w),
            1 => (w, 1. - v),
            2 => (1. - v, 1. - w),
            _ => (1. - w, v),
        };
        let left = gradient(&s.cells[1], [1., v, w]);
        let right = gradient(&s.cells[2], [0., y, z]);
        for (x, y) in left.iter().flatten().zip(right.iter().flatten()) {
            assert!((x - y).abs() < 1e-10, "{seed}: {x} {y}");
        }
        // Cross dependence no longer preserves the complete trace space.
        let p = &mut body.parents[1].controls[7];
        p[axis] += p[3];
        let s = space::build_certified(&body, 4).unwrap();
        assert_eq!(continuity::plan(&body, &s).unwrap().inter, 0);
    }
}

#[test]
fn integer_subdivisions_match_affine_tensor_dimensions_and_budget() {
    for seed in 0..50 {
        let (body, _, _, _) = box_pair(seed);
        let before = body.clone();
        let steps = 3;
        let space = space::build_space(&body, Some(108), steps).unwrap();
        assert_eq!(space.cells.len(), 108);
        assert_eq!(space.ndof, 25 * 7 * 7);
        let plan = continuity::plan(&body, &space).unwrap();
        assert_eq!(plan.inter, 9);
        assert_eq!(plan.lift.free_roots.len(), 14 * 5 * 5);
        assert_eq!(body, before);
    }
    for (count, budget) in [(0, 108), (3, 107), (usize::MAX, usize::MAX)] {
        assert!(refinement::check_budget(4, count, budget).is_err());
    }
}

#[test]
fn thb_rotated_multispan_pairs_reproduce_axial_extension() {
    for seed in 0..50 {
        let (body, job, energy, force) = box_pair(seed);
        let before = body.clone();
        let job = parse(
            &job.to_string()
                .replace("\"max_cells\":4", "\"max_cells\":256"),
        )
        .unwrap();
        let focus = body.parents[0].controls[0];
        let focus = [0, 1, 2].map(|i| focus[i] as f64 / focus[3] as f64);
        let result = run_profile(
            &body,
            &job,
            Some(SingularQuadrature::Auto),
            false,
            4,
            false,
            Some((focus, 1200)),
        )
        .unwrap();
        assert_eq!(body, before);
        let fine = result.field("thb_fine").unwrap().number::<usize>().unwrap();
        let total = result
            .field("independent_scalar_dofs")
            .unwrap()
            .number::<usize>()
            .unwrap();
        assert!(fine > 0 && fine < total);
        assert!(
            (finite(result.field("strain_energy_n_mm").unwrap()).unwrap() / energy - 1.).abs()
                < 1e-8
        );
        let got = vector(result.field("reaction_force_n").unwrap()).unwrap();
        assert!(norm([0, 1, 2].map(|i| force[i] + got[i])) / norm(force) < 1e-8);
    }
}

#[test]
fn thb_refuses_invalid_requests() {
    let (body, _, _, _) = box_pair(0);
    let s = space::build_space(&body, Some(256), 4).unwrap();
    for (steps, x, target) in [(3, 0., 30), (4, f64::NAN, 30), (4, 0., 0)] {
        assert!(thb::build(&s, steps, [x; 3], target, &Default::default()).is_err());
    }
}
