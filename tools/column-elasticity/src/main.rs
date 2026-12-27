use num_traits::ToPrimitive;
use solidcraft_trivariate::{exact::bezier::Q, json::parse, nurbs_body::WideNurbsBody};
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
mod adaptive;
mod cubic;
mod element;
mod faces;
mod integration;
mod mesh;
mod solve;
mod traces;
use mesh::*;
fn main() -> Result<()> {
    let mut args = std::env::args().skip(1).peekable();
    let request = if args.next_if(|s| s == "--faces").is_some() {
        Some(faces::Request {
            fixed: args.next().ok_or("missing clamp operation")?,
            loaded: args.next().ok_or("missing pressure operation")?,
            pressure: args.next().ok_or("missing pressure MPa")?.parse()?,
        })
    } else {
        None
    };
    let adapt = request.is_none() && args.next_if(|s| s == "--adaptive").is_some();
    let cubic = request.is_some() || adapt || args.next_if(|s| s == "--cubic").is_some();
    let mut probes = vec![];
    while cubic && args.next_if(|s| s == "--at").is_some() {
        let mut next = || args.next().ok_or("expected parent u v z");
        probes.push((
            next()?,
            [next()?.parse()?, next()?.parse()?, next()?.parse()?],
        ));
    }
    let h = args
        .next()
        .ok_or("expected spacing and native bodies")?
        .parse::<f64>()?;
    let mut files = 0;
    for file in args {
        let body = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(&file)?)?)?;
        let r = if request.is_some() || adapt || !probes.is_empty() {
            let field = if let Some(req) = &request {
                solve::loaded(&body, h, &BTreeSet::new(), Some(req.resolve(&body)?))?
            } else if adapt {
                adaptive::refine(&body, h)?
            } else {
                solve::refined(&body, h, &BTreeSet::new())?
            };
            for (parent, uvw) in &probes {
                field.report(&body, parent, *uvw)?;
            }
            Ok(field.solution)
        } else if cubic {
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
