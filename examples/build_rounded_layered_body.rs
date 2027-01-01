//! Build a native NURBS body from a rounded section and its layer occupancy.
//! This audit tool does not verify correspondence to a SolidCraft history.

use solidcraft_trivariate::{json, nurbs_body::layered_section};
use std::{error::Error, fs};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let blocks_path = args.next().ok_or("missing blocks JSON path")?;
    let layers_path = args.next().ok_or("missing layers JSON path")?;
    let output_prefix = args.next().ok_or("missing output prefix")?;
    if args.next().is_some() {
        return Err("expected exactly three arguments".into());
    }
    let blocks = json::parse(&fs::read_to_string(blocks_path)?)?;
    let layers = json::parse(&fs::read_to_string(layers_path)?)?;
    let input = layered_section::LayeredSectionInput::from_documents(&blocks, &layers)?;
    let built = layered_section::build(&input)?;
    let body_json = built.body.to_json().to_string();
    fs::write(format!("{output_prefix}.body.json"), body_json)?;
    println!(
        "BODY_ASSEMBLED parents={} interfaces={} boundary_regions={} section_blocks={} loops={} holes={}",
        built.parent_runs,
        built.body.interfaces.len(),
        built.body.boundary_regions.len(),
        built.section.block_count,
        built.section.boundary_loop_count,
        built.section.hole_count,
    );
    Ok(())
}
