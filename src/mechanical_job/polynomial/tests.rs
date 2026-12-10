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
