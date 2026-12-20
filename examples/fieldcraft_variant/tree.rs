use solidcraft_trivariate::{
    json::{object, Json},
    section_patches::NativeFeature,
};

// A revision-local address is never looked up from a STEP entity. The
// companion checks SHA-256 before every request. Recheck the ordered
// target and operation kind after every replacement before accepting it.
fn tree(
    source: &NativeFeature,
) -> Result<Vec<solidcraft_trivariate::section_patches::DesignRow>, &'static str> {
    if source.sweep_view(0).is_some() {
        return Err("use the compiled volume editor for a compiled sweep");
    }
    source.design_rows()
}

pub(super) fn controls(source: &NativeFeature) -> Result<Json, &'static str> {
    use solidcraft_trivariate::{section_patches::DesignKind::*, tolerance::QUANTUM};
    let mut fields = vec![];
    for (i, row) in tree(source)?.into_iter().enumerate() {
        let names: &[&str] = match row.kind {
            Extrusion => &["height"],
            ProfileDepth => &["depth"],
            LateralDepth => &["lateral"],
            ThroughRadius => &["radius"],
            Pocket => &["depth", "radius"],
            Fillet => &["fillet"],
            Chamfer => &["first", "second"],
        };
        if names.len() != row.ticks.len() {
            return Err("unexpected design row");
        }
        for (j, (&name, ticks)) in names.iter().zip(row.ticks).enumerate() {
            fields.push(object([
                ("key", Json::String(format!("tree.{i}.{j}"))),
                ("name", Json::String(name.into())),
                ("row", Json::Number((i + 1).to_string())),
                (
                    "value",
                    Json::Number((ticks as f64 / QUANTUM.denominator as f64).to_string()),
                ),
            ]));
        }
    }
    Ok(Json::Array(fields))
}

pub(super) fn replace(
    mut source: NativeFeature,
    changes: Json,
) -> Result<NativeFeature, &'static str> {
    let Json::Object(mut values) = changes else {
        return Err("invalid design changes");
    };
    let mut rows = tree(&source)?;
    for i in 0..rows.len() {
        let mut changed = false;
        for (j, ticks) in rows[i].ticks.iter_mut().enumerate() {
            if let Some(value) = values.remove(&format!("tree.{i}.{j}")) {
                *ticks = value.number()?;
                changed = true;
            }
        }
        if changed {
            let next = source.with_design_lengths(i, &rows[i].ticks)?;
            if tree(&next)? != rows {
                return Err("variant changed another design operation");
            }
            source = next;
        }
    }
    if !values.is_empty() {
        return Err("unknown design dimension");
    }
    Ok(source)
}
