//! Export strictly certified parents from a replayed native feature for external analysis.
use solidcraft_trivariate::{json::parse, section_patches::NativeFeature};
use std::io::Write;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [input, output] = args.as_slice() else {
        return Err("usage: prepare_regular_parents FEATURE NEW_ANALYSIS_BODY.json".into());
    };
    let source = parse(&std::fs::read_to_string(input)?)?;
    let feature = NativeFeature::from_json(&source)?;
    let body = feature.regular_analysis_parents()?;
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?
        .write_all(body.to_json().to_string().as_bytes())?;
    Ok(())
}
