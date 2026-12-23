//! Offline restart probe. Each invocation gets only a design, or the complete
//! old sidecar text and its reference. No process-local memo is shared.
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::{reference_from_json, verified_revision, NativeFeature},
};
use std::io::{self, Read};

fn run(mode: &str, input: &Json) -> Result<NativeFeature, &'static str> {
    if mode == "create" {
        return NativeFeature::compile_locked_section("section-audit".into(), input.clone());
    }
    let r = reference_from_json(input.field("reference")?)?;
    let mut feature = verified_revision(input.field("text")?.text()?, &r)?;
    if !feature.is_locked_section() {
        return Err("no retained choices");
    }
    match mode {
        "reopen" => (),
        "edit" => {
            let before = feature.revision();
            if let Err(reason) = feature.edit_locked_section(input.field("design")?.clone()) {
                assert_eq!(feature.revision(), before, "refusal changed the revision");
                return Err(reason);
            }
        }
        _ => return Err("expected create, reopen or edit"),
    }
    Ok(feature)
}
fn main() {
    let mode = std::env::args().nth(1).unwrap();
    let mut raw = String::new();
    io::stdin().read_to_string(&mut raw).unwrap();
    let input = parse(&raw).expect("JSON input");
    match run(&mode, &input) {
        Ok(f) => print!("{}", f.revision().0),
        Err(reason) => {
            eprintln!("{reason}");
            std::process::exit(1)
        }
    }
}
