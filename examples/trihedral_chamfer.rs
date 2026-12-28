//! Offline atomic construction. Write the new native body to stdout.
//! Arguments: body.json parent corner-bits dx dy dz operation-id [--step].
//! Prefix with --mapped for fractions of the source parameter domain instead of mm.
//! Supply integers or rational numbers in the selected convention.
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::trihedral::{chamfer, mapped_junction},
    json::parse,
    nurbs_body::WideNurbsBody,
};
fn setback(s: &str) -> Result<Ratio, Box<dyn std::error::Error>> {
    let (a, b) = s.split_once('/').unwrap_or((s, "1"));
    Ok(Ratio::new(a.parse()?, b.parse()?)?)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    let op_fn = if args.first().is_some_and(|s| s == "--mapped") {
        args.remove(0);
        mapped_junction
    } else {
        chamfer
    };
    let step = args.len() == 8 && args.last().is_some_and(|s| s == "--step");
    if step {
        args.pop();
    }
    let [path, parent, corner, x, y, z, op] = args.as_slice() else {
        return Err(
            "expected native body, parent, three corner bits, three setbacks and identity".into(),
        );
    };
    let bits: [u8; 3] = corner.as_bytes().try_into()?;
    if bits.iter().any(|b| !matches!(b, b'0' | b'1')) {
        return Err("invalid corner selection".into());
    }
    let source = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(path)?)?)?;
    let result = op_fn(
        &source,
        parent,
        bits.map(|b| b == b'1'),
        [setback(x)?, setback(y)?, setback(z)?],
        op,
    )?;
    let encoded = result.to_json().to_string();
    if WideNurbsBody::from_json(&parse(&encoded)?)? != result {
        return Err("chamfer replay mismatch".into());
    }
    if step {
        print!("{}", result.export_step_wide()?);
    } else {
        println!("{encoded}");
    }
    Ok(())
}
