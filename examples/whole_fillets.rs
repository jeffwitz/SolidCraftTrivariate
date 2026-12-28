//! Native full-length fillet. Write native JSON or STEP on stdout.
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::rolling::{apply, Request},
    json::parse,
    nurbs_body::WideNurbsBody,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1).peekable();
    let step = args.peek().is_some_and(|a| a == "--step");
    if step {
        args.next();
    }
    let args: Vec<_> = args.collect();
    let [path, parent, k, sides, radius, nu, nz, operation] = args.as_slice() else {
        return Err(
            "expected [--step] body parent axis end_bits radius station_spans arc_spans operation"
                .into(),
        );
    };
    let bits: [u8; 2] = sides.as_bytes().try_into()?;
    if bits.iter().any(|b| !matches!(b, b'0' | b'1')) {
        return Err("invalid support ends".into());
    }
    let (a, b) = radius.split_once('/').unwrap_or((radius, "1"));
    let stock = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(path)?)?)?;
    let round = apply(
        &stock,
        Request::Whole {
            parent,
            axis: k.parse()?,
            upper: bits.map(|b| b == b'1'),
            radius: Ratio::new(a.parse()?, b.parse()?)?,
            spans: [nu.parse()?, nz.parse()?],
            operation,
        },
    )?;
    let json = round.body.to_json().to_string();
    if WideNurbsBody::from_json(&parse(&json)?)? != round.body {
        return Err("whole body replay mismatch".into());
    }
    eprintln!(
        "{} volumes, {} joins, full surface bound {:.9e} mm",
        round.body.parents.len(),
        round.body.interfaces.len(),
        round.max_deviation_mm.to_f64().unwrap()
    );
    if step {
        print!("{}", round.body.export_step_wide()?)
    } else {
        println!("{json}")
    }
    Ok(())
}
