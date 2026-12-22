//! Rebuild the adjacent-face examples without a host or an external reader.
//! Use a new directory; an existing delivery is never overwritten.
#[allow(dead_code)]
#[path = "../tests/references/side_exit.rs"]
mod sketches;

use sketches::{freeform, oval, round, PLACEMENTS};
use solidcraft_trivariate::{json::parse, nurbs_body::NurbsBody};
use std::{env, error::Error, fs, path::PathBuf};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    let [dir] = args.as_slice() else {
        return Err("usage: side_exit NEW_DIRECTORY".into());
    };
    let dir = PathBuf::from(dir);
    fs::create_dir(&dir)?;
    for (i, placement) in PLACEMENTS.into_iter().enumerate() {
        for sketch in [freeform(), oval(), round()] {
            let solid = sketch.build(placement)?;
            let base = dir.join(format!("{}-{i}", sketch.name));
            let json = base.with_extension("json");
            fs::write(&json, solid.body().to_json().to_string())?;
            let restored = NurbsBody::from_json(&parse(&fs::read_to_string(&json)?)?)?;
            if &restored != solid.body() {
                return Err("native round trip changed the body".into());
            }
            fs::write(base.with_extension("step"), restored.export_step()?)?;
            println!(
                "{}: {} parents, {} regular spans, {} interfaces",
                base.display(),
                restored.parents.len(),
                solid.bounds().len(),
                restored.interfaces.len()
            );
        }
    }
    Ok(())
}
