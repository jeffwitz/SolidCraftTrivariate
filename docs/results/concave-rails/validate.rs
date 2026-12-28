use solidcraft_trivariate::{json::parse, nurbs_body::WideNurbsBody};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for stem in std::env::args().skip(1) {
        let doc = parse(&std::fs::read_to_string(format!("{stem}.body.json"))?)?;
        let body = WideNurbsBody::from_json(&doc)?;
        let report = body.validate_structure()?;
        body.validate_interface_orientation()?;
        assert_eq!(doc, body.to_json());
        let step = body.export_step_wide()?;
        std::fs::write(format!("{stem}.step"), step)?;
        println!(
            "{} parents {} spans {} interfaces {} comparison_cells {}",
            stem,
            body.parents.len(),
            report.spans,
            body.interfaces.len(),
            report.compared_interface_cells
        );
    }
    Ok(())
}
