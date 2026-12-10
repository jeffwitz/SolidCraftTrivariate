//! Prepare a temporary complete-side rational Q2 analysis body for external engines.
use solidcraft_trivariate::{json::parse, nurbs_body::NurbsBody};
use std::io::Write;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [input, output] = args.as_slice() else {
        return Err("usage: prepare_q2_body MODEL NEW_ANALYSIS_BODY.json".into());
    };
    let source = parse(&std::fs::read_to_string(input)?)?;
    let mut body = if source.field("schema")?.text()? == "native_nurbs_body_v1" {
        NurbsBody::from_json(&source)?
    } else if source.field("schema")?.text()?
        == solidcraft_trivariate::section_patches::FEATURE_SCHEMA
    {
        solidcraft_trivariate::mechanical_job::native_q2_analysis_body(&source)?
    } else {
        NurbsBody::from_legacy(&source)?
    };
    body.validate_structure()?;
    for parent in &mut body.parents {
        for axis in 0..3 {
            if parent.shape[axis] != parent.degrees[axis] + 1 || parent.degrees[axis] > 2 {
                return Err(
                    "analysis preparation requires single-span parents of degree at most two"
                        .into(),
                );
            }
            if parent.degrees[axis] < 2 {
                *parent = parent
                    .elevate_degree(axis, 2)
                    .map_err(|e| format!("Q2 elevation: {e:?}"))?;
            }
        }
    }
    body.validate_structure()?;
    let json = body.to_json().to_string();
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?
        .write_all(json.as_bytes())?;
    Ok(())
}
