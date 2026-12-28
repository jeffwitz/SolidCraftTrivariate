//! Offline replay. Region indices belong to this immutable body revision only.
use column_elasticity::parents::{solve, Problem};
use solidcraft_trivariate::{json::parse, nurbs_body::WideNurbsBody};
use std::collections::BTreeSet;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let name = args.next().ok_or("expected a native body")?;
    let b = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(name)?)?)?;
    let Some(fixed) = args.next() else {
        b.validate_structure()?;
        for (i, p) in b.parents.iter().enumerate() {
            println!("parent {i} {}", p.id)
        }
        for (i, f) in b.boundary_regions.iter().enumerate() {
            println!(
                "region {i} {} {} {:?}",
                f.feature,
                f.lineage.to_string(),
                f.region
            )
        }
        return Ok(());
    };
    let select = |s: &str| {
        s.split(',')
            .map(str::parse::<usize>)
            .collect::<Result<BTreeSet<_>, _>>()
    };
    let problem = Problem {
        fixed: select(&fixed)?,
        loaded: select(&args.next().ok_or("missing pressure regions")?)?,
        pressure: args.next().ok_or("missing MPa")?.parse()?,
        young: args.next().ok_or("missing E")?.parse()?,
        poisson: args.next().ok_or("missing Poisson ratio")?.parse()?,
        spacing: args.next().ok_or("missing spacing in mm")?.parse()?,
        depth: args.next().ok_or("missing grading depth")?.parse()?,
        order: args.next().ok_or("missing Gauss order")?.parse()?,
    };
    let f = solve(&b, &problem)?;
    println!("parents {} spans {} free {} volume_mm3 {} energy_Nmm {} force_N {:?} reaction_N {:?} residual {}",
        f.parents,f.spans,f.free,f.volume,f.energy,f.applied,f.reaction,f.residual);
    while let Some(parent) = args.next() {
        let mut uvw = [0.; 3];
        for u in &mut uvw {
            *u = args.next().ok_or("expected parent u v w")?.parse()?
        }
        let s = f.sample(parent.parse()?, uvw)?;
        let norm = s.displacement.iter().map(|u| u * u).sum::<f64>().sqrt();
        println!(
            "xyz_mm {:?} u_mm {:?} norm_mm {} stress_MPa {:?}",
            s.position, s.displacement, norm, s.stress
        );
    }
    Ok(())
}
