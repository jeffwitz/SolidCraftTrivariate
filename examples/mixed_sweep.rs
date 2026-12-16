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
    let input = parse(&source)?;
    let atlas = from_operations(&input)?;
    if let Some(flag) = env::args().nth(2) {
        if flag != "--jets" {
            return Err("expected --jets".into());
        }
        let edit = &input.field("edits")?.items()?[0];
        let frame = edit.field("request")?.field("frame")?;
        write_jets(&atlas, frame)?;
        return Ok(());
    }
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
        for g in atlas.basis.groups[i] {
            for j in 4 * g..4 * g + 4 {
                support[j] += 1;
            }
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

// Optional diagnostic stream for the independent two-sided trace check.
// No solver, geometry serialization or downstream API relies on this dump.
fn write_jets(
    a: &solidcraft_trivariate::section_patches::mixed_sweep::Atlas,
    frame: &solidcraft_trivariate::json::Json,
) -> io::Result<()> {
    let mut out = io::BufWriter::new(io::stdout().lock());
    writeln!(out, "{frame}")?;
    writeln!(
        out,
        "{} {} {}",
        a.controls.len(),
        a.cells.len(),
        a.joins.len()
    )?;
    for s in &a.basis.spans {
        write!(out, "S {} {}", s.range[0], s.range[1])?;
        for v in s.rows.iter().flatten() {
            write!(out, " {v}")?;
        }
        writeln!(out)?;
    }
    for [[h, k], [d, e]] in &a.basis.bounds {
        writeln!(out, "B {h} {k} {d} {e}")?;
    }
    for (i, [p, q, r, s]) in a.basis.groups.iter().enumerate() {
        writeln!(out, "C {} {p} {q} {r} {s}", a.basis.strip[i])?;
    }
    for j in &a.joins {
        write!(out, "J {} {} {}", j.cells[0], j.cells[1], j.axis)?;
        if let Some(window) = &j.window {
            for v in window.iter().flatten() {
                write!(out, " {v}")?;
            }
        }
        writeln!(out)?;
    }
    out.flush()
}
