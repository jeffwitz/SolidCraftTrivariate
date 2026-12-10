//! Independent polynomial Q2 displacement on replayed native geometry.
use solidcraft_trivariate::{
    json::parse,
    mechanical_job::{
        solve_certified_polynomial_native, solve_polynomial_native, SingularQuadrature,
    },
};
use std::io::Write;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [feature, job, result, options @ ..] = args.as_slice() else {
        return Err("usage: solve_polynomial_native FEATURE JOB NEW_RESULT [--certified auto|tensor [--stiffness]]".into());
    };
    let feature = parse(&std::fs::read_to_string(feature)?)?;
    let job = parse(&std::fs::read_to_string(job)?)?;
    let output = match options {
        [] => solve_polynomial_native(&feature, &job)?,
        [flag, rule, tail @ ..] if flag == "--certified" => {
            let rule = match rule.to_str() {
                Some("auto") => SingularQuadrature::Auto,
                Some("tensor") => SingularQuadrature::Tensor,
                _ => return Err("expected auto or tensor quadrature".into()),
            };
            let diagnostics = match tail {
                [] => false,
                [flag] if flag == "--stiffness" => true,
                _ => return Err("expected optional --stiffness".into()),
            };
            solve_certified_polynomial_native(&feature, &job, rule, diagnostics)?
        }
        _ => return Err("unknown polynomial solve options".into()),
    };
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(result)?
        .write_all(output.to_string().as_bytes())?;
    Ok(())
}
