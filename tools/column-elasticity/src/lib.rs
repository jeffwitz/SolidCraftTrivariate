//! Cubic elasticity on column bodies, shared by the standalone command and host adapter.
use num_traits::ToPrimitive;
use solidcraft_trivariate::{exact::bezier::Q, json::parse, nurbs_body::WideNurbsBody};
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
mod adaptive;
mod cubic;
#[path = "local.rs"]
mod edge_targets;
mod element;
mod faces;
pub mod host;
mod integration;
mod mesh;
mod shoulder;
mod solve;
pub use solve::parents;
mod study;
mod traces;
mod view;
use mesh::*;
/// Shared entry point of the standalone assessment tool.
pub fn command() -> Result<()> {
    let mut args = std::env::args().skip(1).peekable();
    if args.next_if(|s| s == "--study").is_some() {
        let open = args.next_if(|s| s == "--open").is_some();
        return study::study(args.collect(), open);
    }
    let request = if args.next_if(|s| s == "--faces").is_some() {
        Some(faces::Request {
            fixed: args.next().ok_or("missing clamp operation")?,
            loaded: args.next().ok_or("missing pressure operation")?,
            pressure: args.next().ok_or("missing pressure MPa")?.parse()?,
        })
    } else {
        None
    };
    let grade = if request.is_some() && args.next_if(|s| s == "--grade").is_some() {
        match args.next().as_deref() {
            Some("planar") => shoulder::Mode::Planar,
            Some("height") => shoulder::Mode::Height,
            Some("both") => shoulder::Mode::Both,
            _ => return Err("expected planar, height or both".into()),
        }
    } else {
        shoulder::Mode::Uniform
    };
    let focus = !matches!(grade, shoulder::Mode::Uniform)
        || request.is_some() && args.next_if(|s| s == "--resolve-load").is_some();
    let view = if request.is_some() && args.next_if(|s| s == "--vtu").is_some() {
        Some(args.next().ok_or("missing output path")?)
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
    if view.is_some() && args.len() != 1 {
        return Err("expected one body for display".into());
    }
    let mut files = 0;
    for file in args {
        let body = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(&file)?)?)?;
        let r = if request.is_some() || adapt || !probes.is_empty() {
            let field = if let Some(req) = &request {
                let f = req.resolve(&body)?;
                let marked = if focus {
                    f.footprint(&body)?
                } else {
                    BTreeSet::new()
                };
                solve::profile(&body, h, &marked, Some(f), grade)?
            } else if adapt {
                adaptive::refine(&body, h)?
            } else {
                solve::refined(&body, h, &BTreeSet::new())?
            };
            for (parent, uvw) in &probes {
                field.report(&body, parent, *uvw)?;
            }
            if let Some(path) = &view {
                view::export(&field, path)?;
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

#[cfg(test)]
mod tests_load_sets;
#[cfg(test)]
mod tests_parent;
