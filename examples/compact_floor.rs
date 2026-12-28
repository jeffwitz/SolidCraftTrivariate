//! Offline candidate from a validated column body. Never replace the source.
use solidcraft_trivariate::{
    constraint_system::Ratio, json::parse, nurbs_body::WideNurbsBody,
    section_patches::floor_round::round_floor,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let [input, floor, operation, num, den, stem] = args.as_slice() else {
        return Err(
            "expected input.body.json floor_face operation_id radius_num radius_den output_stem"
                .into(),
        );
    };
    let raw = parse(&std::fs::read_to_string(input)?)?;
    let source = WideNurbsBody::from_json(&raw)?;
    let body = round_floor(
        &source,
        floor,
        operation,
        Ratio::new(num.parse()?, den.parse()?)?,
    )?;
    let doc = body.to_json();
    let read = WideNurbsBody::from_json(&parse(&doc.to_string())?)?;
    let audit = read.validate_structure()?;
    read.validate_interface_orientation()?;
    assert_eq!(doc, read.to_json());
    println!(
        "simple vertices {:?}",
        solidcraft_trivariate::section_patches::certify_vertex_spans(&read)?
    );
    let step = read.export_step_wide()?;
    let unchanged = source
        .parents
        .iter()
        .zip(&read.parents)
        .filter(|(a, b)| a == b)
        .count();
    println!(
        "parents {} unchanged {unchanged} spans {} interfaces {} comparison_cells {}",
        audit.parents,
        audit.spans,
        read.interfaces.len(),
        audit.compared_interface_cells
    );
    std::fs::write(format!("{stem}.body.json"), doc.to_string())?;
    std::fs::write(format!("{stem}.step"), step)?;
    Ok(())
}
