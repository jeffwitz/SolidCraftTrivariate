//! Obtain the physical-grid integration domains without solving a fitted problem.
use solidcraft_trivariate::{
    json::{parse, Json},
    nurbs_body::NurbsBody,
};

mod recipe_columns;
mod thb_moments;

fn main() -> Result<(), &'static str> {
    let path = std::env::args().nth(1).ok_or("expected feature.json")?;
    if path == "--recipe" {
        return recipe_columns::run();
    }
    if path == "--thb-stencil" {
        return thb_moments::stencil::run();
    }
    if path == "--thb-action" {
        return thb_moments::action::run();
    }
    if path == "--thb-moments" {
        return thb_moments::run();
    }
    let value = parse(&std::fs::read_to_string(path).map_err(|_| "read feature")?)?;
    let body = NurbsBody::from_json(value.field("body")?)?;
    body.validate_structure()?;
    let budget = if let Some(limit) = std::env::args().nth(2) {
        use solidcraft_trivariate::section_patches::NativeFeature;
        let feature = NativeFeature::from_json(&value)?;
        if feature.definition_body()?.to_json() != body.to_json() {
            return Err("native mechanical definition does not reproduce the stored body");
        }
        limit.parse().map_err(|_| "invalid cell budget")?
    } else {
        // Standalone diagnostics also accept a derived atlas without history.
        200_000
    };
    let spans = body.certified_spans(budget)?;
    if spans.len() > budget {
        return Err("certified cell budget exceeded");
    }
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
