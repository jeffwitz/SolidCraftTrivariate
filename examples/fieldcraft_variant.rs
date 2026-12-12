//! Replay a detached study variant using the same typed operations as the host.
use solidcraft_trivariate::{
    edge_ops::EdgeOperation,
    exact::bezier::Q,
    json::{parse, Json},
    section_patches::{NativeFeature, NativeOperation},
    tolerance::QUANTUM,
};
use std::io::Write;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [input, output, changes] = args.as_slice() else {
        return Err("expected source, new file and changes".into());
    };
    let json = parse(&std::fs::read_to_string(input)?)?;
    let source = NativeFeature::from_json(&json)?;
    let Json::Object(mut values) = parse(changes)? else {
        return Err("invalid parameter list".into());
    };
    let mut recipe = json.field("section")?.field("base")?.clone();
    if let Some(height) = values.remove("height_mm") {
        let Json::Object(ref mut obj) = recipe else {
            return Err("expected extrusion".into());
        };
        obj.insert("height_mm".into(), height);
    }
    let mut variant = NativeFeature::new(source.uuid().to_owned(), recipe)?;
    for step in source.section().steps() {
        variant.push_step(step.clone())?;
    }
    for (i, edit) in source.edits().iter().enumerate() {
        let mut change = |name: &str| -> Result<Option<i128>> {
            let Some(v) = values.remove(&format!("{i}.{name}")) else {
                return Ok(None);
            };
            let n: i128 = v.number()?;
            if n <= 0 {
                return Err("expected positive dimension".into());
            }
            Ok(Some(n))
        };
        let q = |n: i128| Q::new(n.into(), QUANTUM.denominator.into());
        match edit.operation.clone() {
            NativeOperation::BlindPocket { mut request } => {
                if let Some(n) = change("depth")? {
                    request.pocket.depth = q(n);
                }
                if let Some(n) = change("radius")? {
                    request.pocket.radius = q(n);
                }
                variant.blind_pocket(request)?;
            }
            NativeOperation::CapTreatment {
                selection,
                entities,
                mut operation,
            } => {
                if let EdgeOperation::Fillet { ref mut radius_mm } = operation {
                    if let Some(n) = change("fillet")? {
                        radius_mm.numerator = n;
                        radius_mm.denominator = QUANTUM.denominator;
                    }
                }
                let wall = &selection.wall_feature;
                let contour = wall
                    .strip_prefix("outer/")
                    .or_else(|| wall.strip_prefix("feature/")?.strip_suffix("/wall"))
                    .ok_or("unsupported wall")?;
                variant.cap_edit_entities(contour, selection.upper, operation, entities)?;
            }
            _ => return Err("this operation cannot be replayed by the study editor".into()),
        }
    }
    if !values.is_empty() {
        return Err("unknown study parameter".into());
    }
    let mut file = std::fs::File::create_new(output)?;
    file.write_all(variant.revision().0.as_bytes())?;
    Ok(())
}
