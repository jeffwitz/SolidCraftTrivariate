//! Certify blocks and layers against a SolidCraft history, then write the body.
//! Usage: certify_section_history BLOCKS LAYERS HISTORY [OUTPUT.body.json]
use solidcraft_trivariate::{
    json,
    nurbs_body::layered_section::LayeredSectionInput,
    section_history::{build_from_history, DEFAULT_PIECE_BUDGET},
};
use std::{error::Error, fs};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [blocks, layers, history, output @ ..] = args.as_slice() else {
        return Err("usage: certify_section_history BLOCKS LAYERS HISTORY [OUTPUT]".into());
    };
    let read = |path: &String| -> Result<json::Json, Box<dyn Error>> {
        Ok(json::parse(&fs::read_to_string(path)?)?)
    };
    let input = LayeredSectionInput::from_documents(&read(blocks)?, &read(layers)?)?;
    match build_from_history(&input, &read(history)?, DEFAULT_PIECE_BUDGET) {
        Ok((built, c)) => {
            if let Some(path) = output.first() {
                fs::write(path, built.body.to_json().to_string())?;
            }
            println!(
                "CERTIFIED parents={} maximum_deviation_mm={:.3e} pieces={:?} at_tolerance={:?}",
                built.parent_runs, c.maximum_deviation_mm, c.pieces, c.at_tolerance
            );
            Ok(())
        }
        Err(error) => {
            eprintln!("REFUSED {error}");
            std::process::exit(2)
        }
    }
}
