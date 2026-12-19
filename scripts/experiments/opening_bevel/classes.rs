//! Count native certificate types, with no numerical classification by sampling.
use solidcraft_trivariate::{
    json::parse,
    nurbs_body::{map_class::MapClass, NurbsBody},
};
use std::collections::BTreeMap;
fn main() -> Result<(), &'static str> {
    let file = std::fs::read_to_string("feature.json").map_err(|_| "missing body")?;
    let job = std::fs::read_to_string("job.json").map_err(|_| "missing job")?;
    let budget = parse(&job)?
        .field("plan")?
        .field("max_cells")?
        .number::<usize>()?;
    let body = NurbsBody::from_json(parse(&file)?.field("body")?)?;
    body.validate_structure()?;
    let mut counts = BTreeMap::new();
    for span in body.certified_spans(budget)? {
        let kind = match span.class {
            MapClass::Regular => "regular",
            MapClass::SimpleEdges(_) => "simple_edges",
            MapClass::SimpleVertex(_) => "simple_vertex",
            MapClass::SimplePole(_) => "simple_pole",
            MapClass::QuadraticPole(_) => "quadratic_pole",
            MapClass::Sectors { .. } => "sectors",
        };
        *counts.entry(kind).or_insert(0usize) += 1;
    }
    println!("{counts:?}");
    Ok(())
}
