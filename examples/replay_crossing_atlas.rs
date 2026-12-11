//! Replay an existing transverse cut into a fresh revision for route-C reception.
use solidcraft_trivariate::{json::parse, section_patches::NativeFeature};
use std::{fs, io::Write};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [source, contour, budget, destination] = args.as_slice() else {
        return Err("usage: replay_crossing_atlas FEATURE CONTOUR CELL_BUDGET NEW_FEATURE".into());
    };
    let budget = budget.parse::<usize>()?;
    let stored = parse(&fs::read_to_string(source)?)?;
    let mut feature = NativeFeature::from_json(&stored)?;
    if feature.to_json() != stored || feature.definition_body()? != *feature.body() {
        return Err("stored revision and replay disagree".into());
    }
    let old_parents = feature.body().parents.len();
    let (_, cut) = feature
        .transverse_profile(contour)
        .ok_or("unknown transverse contour")?;
    feature.set_transverse_profile(cut.clone())?;
    let revision = feature.revision();
    let shape = feature.body().conforming_partition_shape(budget)?;
    let cells = shape
        .values()
        .map(|s| s.iter().product::<usize>())
        .sum::<usize>();
    let reopened = NativeFeature::from_json(&feature.to_json())?;
    if reopened.definition_body()? != *feature.body() || reopened.revision() != revision {
        return Err("new revision and replay disagree".into());
    }
    fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(destination)?
        .write_all(revision.0.as_bytes())?;
    println!(
        "original_parents={old_parents} new_parents={} conforming_cells={cells} revision={}",
        shape.len(),
        revision.1
    );
    Ok(())
}
