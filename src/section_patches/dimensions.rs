//! Driving lengths of replayable native features. Host names are independent of identity.
use super::{NativeFeature, NativeOperation};
use crate::{edge_ops::EdgeOperation, exact::bezier::Q, json::Json, tolerance::QUANTUM};
use num_traits::ToPrimitive;
type Result<T> = std::result::Result<T, &'static str>;

pub struct Dimension {
    pub key: String,
    pub comment: String,
    pub name: String,
    pub mm: f64,
}

pub fn dimensions(source: &NativeFeature) -> Result<Vec<Dimension>> {
    if source.is_locked_section() {
        return Err("locked section study edit unsupported");
    }
    let section = source.section();
    if !section
        .to_json()
        .field("base")?
        .field("operations")?
        .items()?
        .is_empty()
    {
        return Err("unsupported layered extrusion");
    }
    let mut list = Vec::new();
    let mut add = |key: String, name: String, id: &str, mm: f64| {
        let hash = crate::digest::sha256_hex(id.as_bytes());
        list.push(Dimension {
            comment: format!("IGA {} {key} {hash}", source.uuid()),
            key,
            name,
            mm,
        });
    };
    add(
        "height_mm".into(),
        "iga_hauteur".into(),
        "extrusion",
        section.height_mm()?,
    );
    for (i, edit) in source.edits().iter().enumerate() {
        match &edit.operation {
            NativeOperation::BlindPocket { request } => {
                let p = &request.pocket;
                for (key, label, v) in [
                    ("depth", "profondeur", &p.depth),
                    ("radius", "rayon", &p.radius),
                ] {
                    add(
                        format!("{i}.{key}"),
                        format!("iga_{label}_{}", i + 1),
                        &p.contour,
                        v.to_f64().ok_or("invalid length")?,
                    );
                }
            }
            NativeOperation::CapTreatment {
                selection,
                entities,
                operation,
            } => {
                if let EdgeOperation::Fillet { radius_mm: r } = operation {
                    add(
                        format!("{i}.fillet"),
                        format!("iga_conge_{}", i + 1),
                        &format!(
                            "{}:{}:{entities:?}",
                            selection.wall_feature, selection.upper
                        ),
                        r.numerator as f64 / r.denominator as f64,
                    );
                }
            }
            _ => return Err("unsupported native parameter replay"),
        }
    }
    Ok(list)
}

pub fn replay(source: &NativeFeature, changes: Json) -> Result<NativeFeature> {
    if source.is_locked_section() {
        return Err("locked section study edit unsupported");
    }
    let Json::Object(mut values) = changes else {
        return Err("invalid parameter list");
    };
    let mut recipe = source.section().to_json().field("base")?.clone();
    if let Some(height) = values.remove("height_mm") {
        let Json::Object(ref mut obj) = recipe else {
            return Err("expected extrusion");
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
                return Err("expected positive dimension");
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
                let contour = super::native_feature::contour_of(wall)
                    .ok()
                    .ok_or("unsupported wall")?;
                variant.cap_edit_entities(contour, selection.upper, operation, entities)?;
            }
            _ => return Err("this operation cannot be replayed by the study editor"),
        }
    }
    if !values.is_empty() {
        return Err("unknown study parameter");
    }
    Ok(variant)
}
