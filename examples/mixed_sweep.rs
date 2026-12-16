//! Diagnostic export of a constructed mixed solid. No persistent CAD format.
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    json::parse,
    section_patches::mixed_sweep::{from_operations, Kind},
};
use std::{
    env, fs,
    io::{self, Write},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let source = fs::read_to_string(env::args().nth(1).ok_or("supply the operation history")?)?;
    let atlas = from_operations(&parse(&source)?)?;
    let prisms = atlas.cells.iter().filter(|c| c.kind != Kind::Hex).count();
    let partial = atlas.joins.iter().filter(|j| j.partial).count();
    let mut support = vec![0; atlas.controls.len()];
    let mut out = io::BufWriter::new(io::stdout().lock());
    writeln!(out, "cell,kind,row,x,y,z,weight")?;
    for (i, c) in atlas.cells.iter().enumerate() {
        let kind = match c.kind {
            Kind::Hex if c.weights.len() == 48 => "cap",
            Kind::Hex => "hex",
            Kind::Prism { right: true } => "right",
            Kind::Prism { right: false } => "left",
        };
        for j in c
            .extraction
            .iter()
            .flat_map(|r| r.keys())
            .collect::<std::collections::BTreeSet<_>>()
        {
            support[*j] += 1;
        }
        for (r, [x, y, z]) in atlas.net(c).iter().enumerate() {
            writeln!(out, "{i},{kind},{r},{x},{y},{z},{}", c.weights[r])?;
        }
    }
    out.flush()?;
    support.sort_unstable();
    eprintln!("{} hex, {prisms} prism, {} interfaces including {partial} partial, {} basis controls, median/max support {}/{} cells, {:.9} mm^3",
        atlas.cells.len()-prisms,atlas.joins.len(),support.len(),support[support.len()/2],support.last().unwrap(),(atlas.volume.to_f64().ok_or("volume range")?+atlas.volume_pi.to_f64().ok_or("volume range")?*std::f64::consts::PI));
    Ok(())
}
