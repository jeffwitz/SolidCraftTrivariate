//! Without a slope: replay the three adjacent-face fixtures in all placements.
//! With a slope: compile the same single closed freeform spline at that slope.
//! No exit, transition parameters, target mesh or external reader are inputs.
#[allow(dead_code)]
#[path = "../tests/references/side_exit.rs"]
mod sketches;

use num_traits::ToPrimitive;
use sketches::{freeform, oval, round, BASE, PLACEMENTS};
use solidcraft_trivariate::{
    exact::bezier::Q, json::parse, nurbs_body::NurbsBody, section_patches::side_exit::Certified,
};
use std::{
    env,
    error::Error,
    fs,
    path::{Path, PathBuf},
};

fn save(base: &Path, solid: Certified) -> Result<(), Box<dyn Error>> {
    let body = solid.body().to_json().to_string();
    let restored = NurbsBody::from_json(&parse(&body)?)?;
    if &restored != solid.body() {
        return Err("native round trip changed the body".into());
    }
    let step = restored.export_step()?;
    fs::write(base.with_extension("json"), body)?;
    fs::write(base.with_extension("step"), step)?;
    println!(
        "{}: {:?}, {} parents, {} regular spans, {} interfaces, wall bound {:.8e} mm",
        base.display(),
        solid.exit(),
        restored.parents.len(),
        solid.bounds().len(),
        restored.interfaces.len(),
        solid.deviation().to_f64().ok_or("invalid wall bound")?
    );
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    const USAGE: &str = "usage: side_exit NEW_DIRECTORY [DEPTH_PER_RUN, e.g. 3/4 or 2]";
    let args: Vec<_> = env::args_os().skip(1).collect();
    match args.as_slice() {
        [dir, slope] => {
            let mut sketch = freeform().single_spline();
            sketch.slope = slope.to_str().ok_or(USAGE)?.parse::<Q>()?;
            let solid = sketch.oblique(BASE)?;
            let dir = PathBuf::from(dir);
            fs::create_dir(&dir)?;
            save(&dir.join("passage"), solid)
        }
        [dir] => {
            let dir = PathBuf::from(dir);
            fs::create_dir(&dir)?;
            for (i, placement) in PLACEMENTS.into_iter().enumerate() {
                for sketch in [freeform(), oval(), round()] {
                    let base = dir.join(format!("{}-{i}", sketch.name));
                    save(&base, sketch.build(placement)?)?;
                }
            }
            Ok(())
        }
        _ => Err(USAGE.into()),
    }
}
