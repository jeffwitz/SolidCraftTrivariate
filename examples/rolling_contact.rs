//! Contact diagnostics by default. --envelope <degree> prints the control
//! table. --smooth-section <spans> <operation> uses interior C1 knots.
//! --section <degree> <operation> [--step] builds a new solid.
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    constraint_system::Ratio, edge_ops::rolling::certify_path, exact::bezier::Q, json::parse,
    nurbs_body::WideNurbsBody,
};
type Error = Box<dyn std::error::Error>;
fn ratio(s: &str) -> Result<Ratio, Error> {
    let (a, b) = s.split_once('/').unwrap_or((s, "1"));
    Ok(Ratio::new(a.parse()?, b.parse()?)?)
}
fn main() -> Result<(), Error> {
    let mut iter = std::env::args().skip(1).peekable();
    let smooth = iter.peek().is_some_and(|s| s == "--smooth-section");
    let section = smooth || iter.peek().is_some_and(|s| s == "--section");
    let degree = if section || iter.peek().is_some_and(|s| s == "--envelope") {
        iter.next();
        Some(iter.next().ok_or("missing fit degree")?.parse::<usize>()?)
    } else {
        None
    };
    let operation = if section {
        Some(iter.next().ok_or("missing operation identity")?)
    } else {
        None
    };
    let step = section && iter.peek().is_some_and(|s| s == "--step");
    if step {
        iter.next();
    }
    let args: Vec<_> = iter.collect();
    let [path, parent, axis, ends, lo, hi, r, pieces] = args.as_slice() else {
        return Err("expected native body, parent, station axis, two end bits, start, end, radius in mm and interval count".into());
    };
    let bits: [u8; 2] = ends.as_bytes().try_into()?;
    if bits.iter().any(|b| !matches!(b, b'0' | b'1')) {
        return Err("invalid support ends".into());
    }
    let body = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(path)?)?)?;
    if let Some(d) = degree {
        if let Some(op) = operation {
            use solidcraft_trivariate::edge_ops::rolling::section;
            let make = if smooth {
                section::smooth
            } else {
                section::construct
            };
            let section = make(
                &body,
                parent,
                axis.parse()?,
                bits.map(|b| b == b'1'),
                [ratio(lo)?, ratio(hi)?],
                ratio(r)?,
                pieces.parse()?,
                d,
                &op,
            )?;
            let json = section.body.to_json().to_string();
            if WideNurbsBody::from_json(&parse(&json)?)? != section.body {
                return Err("section replay mismatch".into());
            }
            eprintln!(
                "New bounded section, {} volumes, {} joins, surface bound {:.9e} mm",
                section.body.parents.len(),
                section.body.interfaces.len(),
                section.max_deviation_mm.to_f64().unwrap()
            );
            if step {
                print!("{}", section.body.export_step_wide()?);
            } else {
                println!("{json}");
            }
            return Ok(());
        }
        let env = solidcraft_trivariate::edge_ops::rolling::envelope::construct(
            &body,
            parent,
            axis.parse()?,
            bits.map(|b| b == b'1'),
            [ratio(lo)?, ratio(hi)?],
            ratio(r)?,
            pieces.parse()?,
            d,
        )?;
        eprintln!("Degrees {:?}, {} controls, {} proof intervals. Displayed upper bounds in mm for contacts {:.9e} and surface {:.9e}.",
            env.degrees,env.controls.len(),env.proof_intervals,env.max_contact_deviation_mm.to_f64().unwrap(),env.max_deviation_mm.to_f64().unwrap());
        println!("i,j,Xw,Yw,Zw,w");
        for (k, [x, y, z, w]) in env.controls.iter().enumerate() {
            println!(
                "{},{},{x},{y},{z},{w}",
                k / (env.degrees[1] + 1),
                k % (env.degrees[1] + 1)
            );
        }
        return Ok(());
    }
    let arcs = certify_path(
        &body,
        parent,
        axis.parse()?,
        bits.map(|b| b == b'1'),
        [ratio(lo)?, ratio(hi)?],
        ratio(r)?,
        pieces.parse()?,
    )?;
    println!("Certified {} connected contact intervals. Display values are rounded. No solid was edited.",arcs.len());
    let show = |v: &[[Q; 2]; 3]| {
        v.each_ref()
            .map(|t| t.each_ref().map(|a| a.to_f64().unwrap_or(f64::NAN)))
    };
    for arc in arcs {
        let [a, b] = &arc.parameters[0][0];
        println!(
            "u [{a}, {b}]\ncenter mm {:?}\nA mm {:?}\nB mm {:?}",
            show(&arc.centers),
            show(&arc.touches[0]),
            show(&arc.touches[1])
        );
    }
    Ok(())
}
