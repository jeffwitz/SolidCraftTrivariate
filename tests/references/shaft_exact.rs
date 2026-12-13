//! Frozen finite cylinder, evaluated by the same constrained Rust solve as the plugin.
use super::*;
use crate::json::parse;
use std::fs;

fn traction([x, y, _]: Vector, amplitude: Vector) -> Vector {
    // J1(t)/r via the entire series, including its limit on the axis.
    let k = 5.135622301840683 / 5.;
    let mut term = k / 2.;
    let mut sum = term;
    for m in 1..32 {
        term *= -k * k * (x * x + y * y) / (4. * f64::from(m * (m + 1)));
        sum += term;
    }
    let factor = amplitude[0] * (1. / 5. + 2. * sum);
    [-y * factor, x * factor, 0.]
}

#[test]
#[ignore = "run the frozen shaft comparison explicitly"]
fn shaft_fields() {
    campaign(false)
}

#[test]
#[ignore = "run the paired weight controls explicitly"]
fn shaft_weight_controls() {
    campaign(true)
}

fn classical([x, y, _]: Vector, _: Vector) -> Vector {
    [-y / 5., x / 5., 0.]
}

fn campaign(controls: bool) {
    let dir = std::path::PathBuf::from(std::env::var("SHAFT_DIR").unwrap());
    fs::create_dir_all(&dir).unwrap();
    let model = parse(include_str!(
        "../../docs/site/box-cylinder/tall/cylinder.model.json"
    ))
    .unwrap();
    let mut body = NurbsBody::from_legacy(&model).unwrap();
    for p in &mut body.parents {
        for [x, y, z, w] in &mut p.controls {
            *x -= 20 * *w;
            *y -= 20 * *w;
            assert_eq!(*z % 3, 0);
            *z = *z / 3 + 4 * *w;
        }
    }
    body.validate_structure().unwrap();
    let job=parse(r#"{"schema":"solidcraft_mechanical_job_v1","material":{"young_mpa":70000,"poisson":0.33},"formulation":"displacement","order":8,"plan":{"schema":"adaptive_refinement_plan_v1","max_cells":8192,"max_depth":0,"steps":[]},"supports":[{"select":{"feature":"*","plane":{"axis":2,"coordinate_mm":0}},"components":[0,1,2]}],"loads":[{"select":{"feature":"*","plane":{"axis":2,"coordinate_mm":12}},"vector_mpa":[1,0,0]}]}"#).unwrap();
    let before = body.clone();
    fs::write(dir.join("body.json"), body.to_json().to_string()).unwrap();
    for (name, n, auto, target) in [
        ("c0-3", 3, false, 0),
        ("c1-5", 5, true, 0),
        ("thb-6", 6, false, 11070),
        ("c0-4", 4, false, 0),
        ("c1-7", 7, true, 0),
        ("thb-8", 8, false, 25416),
    ] {
        let runs: &[(&str, bool, fn(Vector, Vector) -> Vector)] = if controls {
            &[
                ("p-", false, classical),
                ("r-", true, classical),
                ("w-", true, traction),
            ]
        } else {
            &[("", false, traction)]
        };
        for &(prefix, weighted, load) in runs {
            let name = format!("{prefix}{name}");
            let file = dir.join(format!("{name}.json"));
            eprintln!("Solving {name}");
            let result = run_loaded(
                &body,
                &job,
                Some(SingularQuadrature::Auto),
                false,
                n,
                auto,
                (target != 0).then_some(([0., 0., 12.], target)),
                load,
                weighted,
            )
            .unwrap();
            assert_eq!(body, before);
            fs::write(file, result.to_string()).unwrap();
            eprintln!("{name} {}", result.field("free_dofs").unwrap());
            assert!(finite(result.field("relative_residual").unwrap()).unwrap() < 1e-8);
        }
    }
}
