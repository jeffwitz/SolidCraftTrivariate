//! Independent Q2 displacement on a replayed regular native mechanical feature.
use solidcraft_trivariate::{json::parse, mechanical_job::solve_polynomial_native};
use std::io::Write;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [feature, job, result] = args.as_slice() else {
        return Err("usage: solve_polynomial_native FEATURE JOB NEW_RESULT".into());
    };
    let out = solve_polynomial_native(
        &parse(&std::fs::read_to_string(feature)?)?,
        &parse(&std::fs::read_to_string(job)?)?,
    )?;
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(result)?
        .write_all(out.to_string().as_bytes())?;
    Ok(())
}
