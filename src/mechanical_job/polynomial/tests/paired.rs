use super::*;
use crate::nurbs_body::map_class::MapClass;

// X=[0,2] x [0,1]^2 before a positive similarity. The second layer
// fills exactly the interval from the first graph to the loaded face.
fn specimen(kind: usize, seed: usize, taper: i64) -> NurbsBody {
    let mut body = box_pair(0).0;
    let scale = 1 + (seed % 7) as i64;
    for (p, parent) in body.parents.iter_mut().enumerate() {
        let mut controls = vec![];
        for i in 0..=2i64 {
            for j in 0..=2i64 {
                for k in 0..=2i64 {
                    let h = if kind == 0 {
                        12
                    } else if kind == 4 {
                        4 * (j + k)
                    } else if kind == 3 {
                        4 * (i64::from(j == 2) + i64::from(k == 2)) + 2 * j * k
                    } else {
                        16
                    };
                    let x = match (p, i, kind) {
                        (1, _, _) => h + (32 - h) * i / 2,
                        (0, 1, 1) => 4 * j,
                        (0, 1, 2) => 2 * (j + k),
                        _ => h * i / 2,
                    };
                    let xyz = [0, 1, 2].map(|a| {
                        scale * [x, 8 * j, 8 * k + 4 * j * k * taper][(a + seed) % 3]
                            + 16 * (seed as i64) * (a as i64 - 1)
                    });
                    controls.push([xyz[0], xyz[1], xyz[2], 16]);
                }
            }
        }
        *parent = NurbsVolume::from_bezier(&BracketBlock {
            id: parent.id.clone(),
            degrees: [2; 3],
            controls,
        })
        .unwrap();
    }
    body
}

fn job(shear: bool, level: usize) -> Json {
    let load = if shear { "[0,0,1]" } else { "[1,0,0]" };
    let nu = if shear { "0.3" } else { "0" };
    parse(&format!(r#"{{"schema":"solidcraft_mechanical_job_v1","material":{{"young_mpa":1000,"poisson":{nu}}},"formulation":"displacement","order":8,"plan":{{"schema":"adaptive_refinement_plan_v1","max_cells":256,"max_depth":{level},"steps":[]}},"supports":[{{"select":{{"feature":"clamp"}},"components":[0,1,2]}}],"loads":[{{"select":{{"feature":"loaded"}},"vector_mpa":{load}}}]}}"#)).unwrap()
}

#[test]
fn transformed_partition_pairs() {
    for seed in 0..50 {
        for kind in 0..5 {
            let body = specimen(kind, seed, (seed % 2) as i64);
            let original = body.to_json();
            let spans = body.certified_spans(2).unwrap();
            assert_eq!(spans.len(), 2);
            assert!(matches!(spans[1].class, MapClass::Regular));
            assert!(matches!(
                (kind, &spans[0].class),
                (0, MapClass::Regular)
                    | (1, MapClass::SimpleEdges(_))
                    | (2, MapClass::SimpleVertex(_))
                    | (3, MapClass::QuadraticPole(_))
                    | (4, MapClass::SimplePole(_))
            ));
            assert!(body.certified_spans(1).is_err());
            assert_eq!(body.to_json(), original);
        }
    }
}

#[test]
fn matched_prism_solves() {
    for taper in 0..=1 {
        let area = 1. + 0.5 * taper as f64;
        for kind in 0..5 {
            let body = specimen(kind, 0, taper);
            let original = body.to_json();
            for shear in [false, true] {
                for level in 0..=usize::from(shear) {
                    let input = job(shear, level);
                    let result =
                        solve_body(&body, &input, Some(SingularQuadrature::Auto), false, level)
                            .unwrap();
                    let val = |name| finite(result.field(name).unwrap()).unwrap();
                    assert!((val("integrated_volume_mm3") - 2. * area).abs() < 1e-10);
                    assert!(val("relative_residual") < 1e-8);
                    if !shear {
                        assert!((val("strain_energy_n_mm") - 0.001 * area).abs() < 1e-11);
                    }
                    let r = vector(result.field("reaction_force_n").unwrap()).unwrap();
                    assert!((r[if shear { 2 } else { 0 }] + area).abs() < 1e-8);
                    if let Some(dir) = std::env::var_os("SCT_PAIRS") {
                        let f = std::path::PathBuf::from(dir)
                            .join(format!("case-{taper}-{kind}-{shear}-{level}.json"));
                        std::fs::write(
                            f,
                            object([
                                ("body", original.clone()),
                                ("job", input),
                                ("result", result),
                            ])
                            .to_string(),
                        )
                        .unwrap();
                    }
                    assert_eq!(original, body.to_json());
                }
            }
        }
    }
}

#[path = "../../../../tests/references/affine_net.rs"]
mod affine_net;

#[test]
fn fixed_denominator_affine_controls() {
    for seed in 0..50 {
        for kind in 0..5 {
            let b = specimen(kind, seed, (seed % 2) as i64);
            for span in b.certified_spans(2).unwrap() {
                let net = span.source.block;
                assert_eq!(affine_net::obstruction(net.degrees, &net.controls), None);
            }
        }
    }
}
