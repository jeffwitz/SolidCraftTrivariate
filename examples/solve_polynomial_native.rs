//! Independent polynomial Q2 displacement on replayed native geometry.
use solidcraft_trivariate::{
    json::parse,
    mechanical_job::{
        solve_certified_polynomial_native_at_h_level, solve_polynomial_native, SingularQuadrature,
    },
};
use std::io::Write;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [feature, job, result, options @ ..] = args.as_slice() else {
        return Err("usage: solve_polynomial_native FEATURE JOB NEW_RESULT [--certified auto|tensor] [--h-level N] [--stiffness]".into());
    };
    let feature = parse(&std::fs::read_to_string(feature)?)?;
    let job = parse(&std::fs::read_to_string(job)?)?;
    let mut rule = None;
    let mut h_level = 0usize;
    let mut h_level_given = false;
    let mut diagnostics = false;
    let mut i = 0;
    while i < options.len() {
        match options[i].to_str() {
            Some("--certified") if i + 1 < options.len() => {
                rule = Some(match options[i + 1].to_str() {
                    Some("auto") => SingularQuadrature::Auto,
                    Some("tensor") => SingularQuadrature::Tensor,
                    _ => return Err("expected auto or tensor quadrature".into()),
                });
                i += 2;
            }
            Some("--h-level") if i + 1 < options.len() => {
                h_level = options[i + 1]
                    .to_str()
                    .ok_or("h level must be an integer")?
                    .parse()?;
                h_level_given = true;
                i += 2;
            }
            Some("--stiffness") if !diagnostics => {
                diagnostics = true;
                i += 1;
            }
            _ => return Err("unknown polynomial solve options".into()),
        }
    }
    let output = match rule {
        None if h_level_given || diagnostics => {
            return Err("h refinement and stiffness diagnostics require --certified".into())
        }
        None => solve_polynomial_native(&feature, &job)?,
        Some(rule) => solve_certified_polynomial_native_at_h_level(
            &feature,
            &job,
            rule,
            h_level,
            diagnostics,
        )?,
    };
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(result)?
        .write_all(output.to_string().as_bytes())?;
    Ok(())
}
