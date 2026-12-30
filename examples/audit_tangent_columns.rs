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
    let body = audit.body;
    let step = body.export_step_wide()?;
    let mut changes = String::from("previous\tnext\tx\ty\tX\tY\tlocal_mm2\n");
    for e in &audit.changes {
        let [a, b] = &e.from;
        let [x, y] = &e.to;
        changes.push_str(&format!(
            "{}\t{}\t{a}\t{b}\t{x}\t{y}\t{}\n",
            e.previous, e.next, e.local_mm2
        ));
    }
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
