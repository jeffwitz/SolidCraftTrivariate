//! Private diagnostic stream for the common driver, not a CAD format.
use solidcraft_trivariate::{
    analysis_recipe::{prepare, View},
    json::{object, parse, Json},
    section_patches::NativeFeature,
};

fn text(x: impl ToString) -> Json {
    Json::String(x.to_string())
}
fn number(x: usize) -> Json {
    Json::Number(x.to_string())
}
fn certified(mut row: Json, e: solidcraft_trivariate::analysis_annulus::Element) {
    if let (Json::Object(fields), Json::Object(proof)) = (
        &mut row,
        object([
            ("degree", Json::Array(e.degree.map(number).to_vec())),
            ("det_lower", text(e.proof.det_lower)),
            ("kappa_squared_upper", text(e.proof.kappa2_squared_upper)),
            (
                "controls",
                Json::Array(
                    e.net
                        .iter()
                        .map(|p| Json::Array(p.iter().map(text).collect()))
                        .collect(),
                ),
            ),
        ]),
    ) {
        fields.extend(proof);
    }
    println!("{row}");
}
fn stream(v: View, source: Option<&NativeFeature>) {
    for (i, c) in v.columns.into_iter().enumerate() {
        for (z, e) in c.elements.into_iter().enumerate() {
            let wall = c
                .wall
                .as_ref()
                .filter(|(_, j, _)| z >= *j)
                .map(|(side, _, s)| {
                    object([
                        ("side", number(*side)),
                        ("operation", text(&s.operation)),
                        ("entity", text(&s.entity)),
                        (
                            "interval",
                            Json::Array(s.interval.iter().map(text).collect()),
                        ),
                    ])
                })
                .unwrap_or(Json::Null);
            let mut row = object([
                ("column", number(i)),
                ("layer", number(z)),
                ("layers", number(v.layers)),
                ("floor", v.floor_layer.map(number).unwrap_or(Json::Null)),
                ("stock", text(&v.stock)),
                (
                    "opening",
                    v.opening.as_ref().map(text).unwrap_or(Json::Null),
                ),
                ("wall", wall),
            ]);
            if let (Some(feature), Json::Object(fields)) = (source, &mut row) {
                fields.insert(
                    "native_parent_id".into(),
                    text(&feature.body().parents[i].id),
                );
            }
            certified(row, e);
        }
    }
}

fn unsupported(reason: &str) -> ! {
    eprintln!("{reason}");
    std::process::exit(3)
}
pub(super) fn run() -> Result<(), &'static str> {
    let input =
        parse(&std::io::read_to_string(std::io::stdin()).map_err(|_| "read complete recipe")?)?;
    let budget = std::env::args()
        .nth(2)
        .ok_or("missing recipe budget")?
        .parse()
        .map_err(|_| "bad recipe budget")?;
    let base = if input.field("schema").is_ok() {
        let feature = NativeFeature::from_json(&input)?;
        if let Some(view) = feature.rim_spans(budget) {
            let columns = match view {
                Ok(v) => v,
                Err("compiled sweep cell budget") => unsupported("compiled sweep cell budget"),
                Err(e) => return Err(e),
            };
            for (p, spans) in feature.body().parents.iter().zip(columns) {
                for (j, e) in spans.into_iter().enumerate() {
                    certified(
                        object([("native_parent_id", text(&p.id)), ("span", number(j))]),
                        e,
                    );
                }
            }
            return Ok(());
        }
        if let Some(view) = feature.sweep_view(budget) {
            // Compiled revisions have already passed full replay. Extract
            // the stored atlas, never plan an independent mechanical copy.
            return match view {
                Ok(v) => Ok(stream(v, Some(&feature))),
                Err("compiled sweep cell budget") => unsupported("compiled sweep cell budget"),
                Err(e) => Err(e),
            };
        }
        if feature.definition_body()?.to_json() != *input.field("body")? {
            return Err("native mechanical definition does not reproduce the stored body");
        }
        if !feature.edits().is_empty()
            || !feature.section().steps().is_empty()
            || !feature.section().caps().is_empty()
        {
            unsupported("edited history needs another construction");
        }
        input.field("section")?.field("base")?
    } else {
        &input
    };
    match prepare(base, budget) {
        Ok(v) => stream(v, None),
        Err(reason) => unsupported(reason),
    }
    Ok(())
}
