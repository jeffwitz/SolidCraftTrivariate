//! Reproduce the sharp design-edge census or inspect a supplied native model.
use solidcraft_trivariate::{
    embedded_edge_census::census,
    interchange,
    json::{self, object, Json},
};
use std::{collections::BTreeMap, path::Path};
#[path = "../tests/references/embedded_edge_corpus.rs"]
mod corpus;

fn s(value: impl Into<String>) -> Json {
    Json::String(value.into())
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let output = match args.as_slice() {
        [mode, input, _] if mode == "model" => census(&json::parse(
            &std::fs::read_to_string(input).map_err(|e| e.to_string())?,
        )?)?,
        [mode, _] if mode == "corpus" => {
            let mut cases = corpus::multiblock()
                .into_iter()
                .map(|(id, _, recipe)| (id, recipe))
                .collect::<Vec<_>>();
            cases.extend(corpus::named());
            let mut rows = Vec::new();
            let mut totals = BTreeMap::<String, usize>::new();
            for (id, recipe) in cases {
                eprintln!("census: {id}");
                let result = interchange::build(&recipe)
                    .map_err(str::to_owned)
                    .and_then(|model| {
                        if let Ok(directory) = std::env::var("EMBEDDED_EDGE_CENSUS_MODELS") {
                            std::fs::create_dir_all(&directory).map_err(|e| e.to_string())?;
                            std::fs::write(
                                Path::new(&directory).join(format!("{id}.json")),
                                model.to_string(),
                            )
                            .map_err(|e| e.to_string())?;
                        }
                        census(&model)
                    });
                let result = match result {
                    Ok(result) => {
                        if let Json::Object(counts) = result.field("class_role_shape_turn_q")? {
                            for (key, value) in counts {
                                *totals.entry(key.clone()).or_default() +=
                                    value.number::<usize>()?;
                            }
                        }
                        result
                    }
                    Err(reason) => object([("status", s("refused")), ("reason", s(reason))]),
                };
                rows.push(object([
                    ("case", s(id)),
                    ("source_recipe", recipe),
                    ("census", result),
                ]));
            }
            object([
                ("kind",s("capability inventory; no template admission")),
                ("source_revision",s("1139d70")),
                ("command",s("cargo run --offline --release --example embedded_edge_census -- corpus docs/cad/embedded-edge-census/census.json")),
                ("class_role_shape_turn_q",Json::Object(totals.into_iter().map(|(k,v)|(k,Json::Number(v.to_string()))).collect())),
                ("cases",Json::Array(rows)),
            ])
        }
        _ => return Err("usage: embedded_edge_census corpus OUTPUT | model MODEL OUTPUT".into()),
    };
    let path = Path::new(args.last().unwrap());
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    std::fs::write(path, output.to_string()).map_err(|e| e.to_string())
}
