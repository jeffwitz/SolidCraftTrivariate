use solidcraft_trivariate::{json::parse, nurbs_body::NurbsBody};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for k in std::env::args().skip(1) {
        let b = NurbsBody::from_json(&parse(&std::fs::read_to_string(format!(
            "{k}.native.json"
        ))?)?)
        .map_err(|e| format!("{e:?}"))?;
        let s = b.validate_structure().map_err(|e| format!("{e:?}"))?;
        b.validate_interface_orientation()
            .map_err(|e| format!("{e:?}"))?;
        println!(
            "{k}: {s:?} tensor closure {:?}",
            b.conforming_partition_shape(4096)
        );
        std::fs::write(format!("{k}.native.step"), b.export_step_split_edges()?)?;
    }
    Ok(())
}
