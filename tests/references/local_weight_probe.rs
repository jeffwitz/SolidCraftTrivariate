//! Test-only common quadratic denominator on a selected layer component.
use super::*;
use std::{env, fs, path::PathBuf};

fn attach(_: &NurbsBody, s: &mut Space) -> Result<Vec<Ratio>> {
    let input = fs::read_to_string(env::var("SCT_LAYER").unwrap()).unwrap();
    let mut weights = vec![None; s.ndof];
    let mut directions = vec![None; s.cells.len()];
    for line in input.lines() {
        let values = line
            .split_whitespace()
            .map(|x| x.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        let [i, a, flip] = values[..] else {
            return Err("invalid layer row");
        };
        if a >= 3 || flip > 1 || i >= directions.len() || directions[i].replace((a, flip)).is_some()
        {
            return Err("invalid direction");
        }
    }
    for (c, dir) in s.cells.iter_mut().zip(directions) {
        if c.pole.is_some() {
            return Err("collapsed trace unsupported");
        }
        let mut local = [Ratio::one(); 27];
        for (i, &id) in c.dofs.iter().enumerate() {
            if let Some((a, flip)) = dir {
                let t = index(i)[a];
                let t = if flip == 1 { 2 - t } else { t };
                local[i] = Ratio::new(4 + (t * t) as i128, 4)?;
            }
            if weights[id]
                .replace(local[i])
                .is_some_and(|old| old != local[i])
            {
                return Err("incompatible denominator traces");
            }
        }
        c.shaft_weights = Some(Box::new(local));
    }
    weights
        .into_iter()
        .collect::<Option<_>>()
        .ok_or("missing weights")
}

#[test]
#[ignore = "explicit experimental study directory"]
fn local_weight_solve() {
    let root = PathBuf::from(env::var("SCT_STUDY").unwrap());
    let read =
        |file: &str| crate::json::parse(&fs::read_to_string(root.join(file)).unwrap()).unwrap();
    let feature = read("feature.json");
    let job = read("job.json");
    let body = NativeFeature::from_json(&feature)
        .unwrap()
        .replayed_analysis_parents()
        .unwrap();
    let result = run_geometry(
        None,
        &body,
        &job,
        Some(SingularQuadrature::Auto),
        false,
        1,
        true,
        None,
        |_, v| v,
        crate::tolerance::DESKTOP_RESIDUAL,
        Some(attach),
    )
    .unwrap();
    let mut out = fs::File::create_new(env::var("SCT_OUTPUT").unwrap()).unwrap();
    use std::io::Write;
    write!(out, "{result}").unwrap();
}
