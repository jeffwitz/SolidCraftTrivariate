//! Rebuild a copy of a native history with balanced sweep handles.
use solidcraft_trivariate::{
    json,
    section_patches::{NativeFeature, NativeOperation},
};
use std::io::Write;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [source, output] = args.as_slice() else {
        return Err("usage: gauge_probe FEATURE.json NEW_FEATURE.json".into());
    };
    let mut feature = NativeFeature::from_json(&json::parse(&std::fs::read_to_string(source)?)?)?;
    if feature.definition_body()?.to_json() != feature.body().to_json() {
        return Err("source history does not replay".into());
    }
    let Some(NativeOperation::TransverseProfile { request }) =
        feature.edits().first().map(|edit| edit.operation.clone())
    else {
        return Err("expected a transverse profile as first edit".into());
    };
    let old = feature.body().to_json();
    feature.set_balanced_transverse_profile(request)?;
    let body = feature.body();
    if body.to_json() == old {
        return Err("no changed sweep partition".into());
    }
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    let data = feature.to_json();
    if NativeFeature::from_json(&data)?
        .definition_body()?
        .to_json()
        != body.to_json()
    {
        return Err("balanced history does not replay".into());
    }
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?
        .write_all(data.to_string().as_bytes())?;
    println!("{} parents", body.parents.len());
    Ok(())
}
