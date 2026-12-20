//! Read-only bridge to the native classifier. Emit both domains: a view
//! may retain its wider source on integer control encoding overflow.
use solidcraft_trivariate::{
    json::parse,
    nurbs_body::{map_class::MapClass, NurbsBody},
};
fn main() -> Result<(), &'static str> {
    let file = std::fs::read_to_string(std::env::args().nth(1).ok_or("need input")?)
        .map_err(|_| "missing body")?;
    let job = std::fs::read_to_string("job.json").map_err(|_| "missing budget")?;
    let budget = parse(&job)?
        .field("plan")?
        .field("max_cells")?
        .number::<usize>()?;
    let body = NurbsBody::from_json(parse(&file)?.field("body")?)?;
    for span in body.certified_spans(budget)? {
        let kind = match span.class {
            MapClass::Regular => "regular",
            MapClass::SimpleEdges(_) => "simple_edges",
            MapClass::SimpleVertex(_) => "simple_vertex",
            MapClass::SimplePole(_) => "simple_pole",
            MapClass::QuadraticPole(_) => "quadratic_pole",
            MapClass::Sectors { .. } => "sectors",
        };
        let src = span.source;
        let domains = [span.bounds, src.domain]
            .map(|d| d.map(|p| p.map(|x| [x.numerator(), x.denominator()])));
        // Tab-delimited internal diagnostic, with the parent last.
        println!(
            "{}\t{:?}\t{:?}\t{:?}\t{}",
            kind, domains, src.block.degrees, src.block.controls, src.parent_id
        );
    }
    Ok(())
}
