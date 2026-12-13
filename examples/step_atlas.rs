//! Validate a history-free atlas or solve it without synthesizing a feature.
use solidcraft_trivariate::{
    json::parse,
    mechanical_job::solve_certified_body,
    nurbs_body::{map_class::MapClass, NurbsBody},
    tolerance::QUANTUM,
};
use std::io::Write;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args == ["--quantum"] {
        println!(
            "{} {} {}",
            QUANTUM.numerator,
            QUANTUM.denominator,
            solidcraft_trivariate::tolerance::approx_mm()
        );
        return Ok(());
    }
    let [source, dest, rest @ ..] = args.as_slice() else {
        return Err("BODY NEW_STEP or BODY NEW_RESULT JOB".into());
    };
    let body = NurbsBody::from_json(&parse(&std::fs::read_to_string(source)?)?)?;
    body.validate_structure()?;
    if body
        .certified_spans(body.parents.len())?
        .iter()
        .any(|span| !matches!(span.class, MapClass::Regular))
    {
        return Err("expected regular single-span charts".into());
    }
    let output = match rest {
        [] => body.export_step_split_edges()?,
        [job] => solve_certified_body(&body, &parse(&std::fs::read_to_string(job)?)?)?.to_string(),
        _ => return Err("unexpected arguments".into()),
    };
    std::fs::File::create_new(dest)?.write_all(output.as_bytes())?;
    Ok(())
}
