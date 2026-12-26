use num_traits::ToPrimitive;
use solidcraft_trivariate::{exact::bezier::Q, json::parse, nurbs_body::WideNurbsBody};
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
mod cubic;
mod element;
mod integration;
mod mesh;
mod solve;
mod traces;
use mesh::*;
fn main() -> Result<()> {
    let mut args = std::env::args().skip(1).peekable();
    let cubic = args.next_if(|s| s == "--cubic").is_some();
    let h = args
        .next()
        .ok_or("expected spacing and native bodies")?
        .parse::<f64>()?;
    let mut files = 0;
    for file in args {
        let body = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(&file)?)?)?;
        let r = if cubic {
            solve::smooth(&body, h)
        } else {
            solve::run(&body, h)
        }?;
        println!(
            "{file} {} {} {} {} {} {} {} {}",
            r.displacement.len(),
            r.work,
            r.volume,
            r.residual,
            r.shared,
            r.gauges,
            r.audit.jump,
            r.audit.affine
        );
        files += 1;
    }
    if files == 0 {
        return Err("no native bodies".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests;
