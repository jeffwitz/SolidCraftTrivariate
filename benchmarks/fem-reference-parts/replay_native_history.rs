//! Offline equivalent of the SolidCraft "Volumes IGA" placement.
//! Input is an export from a reopened design. Write into a new private
//! directory. The caller publishes the three files together after checking
//! the host. This tool cannot qualify a mechanical study.
use solidcraft_trivariate::{json::parse, section_patches::solidcraft_columns::Construction};
use std::{env, fs, path::PathBuf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    let history = fs::read_to_string(args.next().ok_or("missing timeline export")?)?;
    let out = PathBuf::from(args.next().ok_or("missing new output directory")?);
    if args.next().is_some() || out.exists() {
        return Err("expected TIMELINE.json NEW_OUTPUT_DIRECTORY".into());
    }
    let input = parse(&history)?;
    let plan = Construction::plan(&input)?;
    let (construction, bound) = plan.description();
    let placed = plan.place()?;
    let body = placed.body;
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    let step = body.export_step_wide()?;
    let regularity = match placed.layer_contacts.as_deref() {
        Some([]) => "strict",
        Some(_) => "isolated_simple_vertices",
        None => "constructor_specific",
    };
    fs::create_dir(&out)?;
    fs::write(out.join("placed.body.json"), body.to_json().to_string())?;
    fs::write(out.join("placed.step"), step)?;
    fs::write(out.join("placed.timeline.json"), history)?;
    println!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}",
        body.parents.len(),
        body.interfaces.len(),
        body.boundary_regions.len(),
        construction,
        placed.route.label(),
        regularity,
        bound.as_deref().unwrap_or("-")
    );
    Ok(())
}
