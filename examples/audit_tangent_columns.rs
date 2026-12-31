//! Offline only. Write the audit log and a recovered geometry, never the
//! trial partition. This program does not publish to a CAD or solver host.
use solidcraft_trivariate::{json::parse, section_patches::columns::tangent_review};
use std::{env, fs, path::PathBuf};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    let src = args.next().ok_or("missing timeline export")?;
    let out = PathBuf::from(args.next().ok_or("missing output directory")?);
    if args.next().is_some() || out.exists() {
        return Err("expected TIMELINE.json NEW_OUTPUT_DIRECTORY".into());
    }
    let data = parse(&fs::read_to_string(src)?)?;
    let audit = tangent_review(&data)?;
    let changes = audit.change_record();
    if let Some(bound) = audit.profile_bound_mm {
        println!("Maximum profile adjustment {bound} mm");
    }
    let body = audit.body;
    let step = body.export_step_wide()?;
    fs::create_dir(&out)?;
    fs::write(out.join("changes.tsv"), changes)?;
    fs::write(out.join("vertices.txt"), format!("{:?}", audit.isolated))?;
    fs::write(out.join("review.step"), step)?;
    fs::write(out.join("review.body.json"), body.to_json().to_string())?;
    println!(
        "{} parents, {} interfaces, {} point changes, {} isolated vertices",
        body.parents.len(),
        body.interfaces.len(),
        audit.changes.len(),
        audit.isolated.len()
    );
    Ok(())
}
