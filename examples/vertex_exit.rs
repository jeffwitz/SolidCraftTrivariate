//! The same closed spline as the edge example. Pass a physical direction
//! in world XYZ: the entry is at Z=60, the cube occupies [0,60]^3.
#[allow(dead_code)]
#[path = "../tests/references/side_exit.rs"]
mod sketches;
use num_traits::ToPrimitive;
use sketches::{freeform, BASE};
use solidcraft_trivariate::{exact::bezier::Q, json::parse, nurbs_body::NurbsBody};
use std::{env, error::Error, fs, path::Path};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = env::args().skip(1).collect();
    let [directory, x, y, z] = args.as_slice() else {
        return Err(
            "usage: vertex_exit NEW_DIRECTORY DX DY DZ (world direction, e.g. 1 -1 -2)".into(),
        );
    };
    let direction = [-x.parse::<Q>()?, y.parse::<Q>()?, -z.parse::<Q>()?];
    let solid = freeform()
        .single_spline()
        .spatial(BASE, [60; 3], direction)?;
    let body = solid.body().to_json().to_string();
    let restored = NurbsBody::from_json(&parse(&body)?)?;
    if &restored != solid.body() {
        return Err("native round trip changed the body".into());
    }
    let step = restored.export_step()?;
    let dir = Path::new(directory);
    fs::create_dir(dir)?;
    fs::write(dir.join("passage.json"), body)?;
    fs::write(dir.join("passage.step"), step)?;
    println!(
        "{}: {:?}, {} parents, {} regular spans, {} interfaces, wall bound {:.8e} mm",
        dir.display(),
        solid.exit(),
        restored.parents.len(),
        solid.bounds().len(),
        restored.interfaces.len(),
        solid.deviation().to_f64().ok_or("invalid wall bound")?
    );
    Ok(())
}
