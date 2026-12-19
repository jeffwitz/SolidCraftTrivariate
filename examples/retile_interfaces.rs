//! Analysis copy only. Read an audited feature, never overwrite a CAD companion.
use solidcraft_trivariate::{
    json::{object, parse},
    nurbs_body::NurbsBody,
};
fn main() -> Result<(), &'static str> {
    let mut args = std::env::args().skip(1);
    let file =
        std::fs::read_to_string(args.next().ok_or("feature path")?).map_err(|_| "missing input")?;
    let factor = args
        .next()
        .ok_or("compression factor")?
        .parse()
        .map_err(|_| "invalid factor")?;
    let budget = args
        .next()
        .ok_or("cell budget")?
        .parse()
        .map_err(|_| "invalid budget")?;
    let original = NurbsBody::from_json(parse(&file)?.field("body")?)?;
    let (body, splices) = original.retile_compressed(factor, budget)?;
    for s in splices {
        eprintln!("{s:?}");
    }
    eprintln!(
        "{} to {} parents; {} to {} interfaces",
        original.parents.len(),
        body.parents.len(),
        original.interfaces.len(),
        body.interfaces.len()
    );
    println!("{}", object([("body", body.to_json())]));
    Ok(())
}
