use solidcraft_trivariate::{json::parse, nurbs_body::NurbsBody};
fn main() -> Result<(), String> {
    let path = std::env::args().nth(1).ok_or("need input")?;
    let content = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let parsed = parse(&content)?;
    let solid = NurbsBody::from_json(parsed.field("body")?)?;
    solid.validate_interface_orientation()?;
    print!("{}", solid.export_step()?);
    Ok(())
}
