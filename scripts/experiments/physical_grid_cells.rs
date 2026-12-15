//! Obtain the physical-grid integration domains without solving a fitted problem.
use solidcraft_trivariate::{
    json::{parse, Json},
    nurbs_body::NurbsBody,
};

fn main() -> Result<(), &'static str> {
    let path = std::env::args().nth(1).ok_or("expected feature.json")?;
    let value = parse(&std::fs::read_to_string(path).map_err(|_| "read feature")?)?;
    let body = NurbsBody::from_json(value.field("body")?)?;
    body.validate_structure()?;
    let spans = body.certified_spans(200_000)?;
    for s in spans {
        let domain = s
            .source
            .domain
            .map(|r| r.map(|x| x.numerator() as f64 / x.denominator() as f64));
        println!(
            r#"{{"native_parent_id":{},"domain":{:?}}}"#,
            Json::String(s.source.parent_id),
            domain
        );
    }
    Ok(())
}
