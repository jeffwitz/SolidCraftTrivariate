//! An editable, revision-bound view. Only the authenticated native operation
//! supplies the targets and parameter names. No pick is recreated from STEP.
use super::*;
use crate::craft::plugin::{
    forms,
    types::{Datum, Value as Cell},
    ui,
};
use solidcraft_trivariate::{
    section_patches::{DesignKind, DesignRow},
    tolerance::QUANTUM,
};

const PANEL: &str = "historique";
const STALE: &str =
    "Historique périmé. Cliquez sur Relire, puis sélectionnez à nouveau l’opération.";

fn form(kind: DesignKind) -> (&'static str, &'static str, &'static [&'static str]) {
    use DesignKind::*;
    let (entry, fr, en, fields): (_, _, _, &[&str]) = match kind {
        Extrusion => ("tree-height", "Extrusion", "Extrude", &["height_mm"]),
        ProfileDepth => ("tree-cut", "Coupe", "Cut", &["depth_mm"]),
        LateralDepth => ("tree-cut", "Coupe latérale", "Side cut", &["depth_mm"]),
        Pocket => ("tree-pocket", "Poche", "Pocket", &["depth_mm", "radius_mm"]),
        ThroughRadius => ("tree-bore", "Perçage", "Bore", &["radius_mm"]),
        Fillet => ("tree-fillet", "Congé", "Fillet", &["radius_mm"]),
        Chamfer => (
            "tree-chamfer",
            "Chanfrein",
            "Chamfer",
            &["distance_mm", "second_mm"],
        ),
    };
    (
        entry,
        if crate::simulation_workspace::english() {
            en
        } else {
            fr
        },
        fields,
    )
}

fn row_params(row: &DesignRow, key: &str) -> Value {
    let mut args = json!({"row":key});
    for (field, &length) in form(row.kind).2.iter().zip(&row.ticks) {
        args[*field] = json!(length as f64 / QUANTUM.denominator as f64);
    }
    args
}

fn rows(feature: &NativeFeature, id: u64, revision: &str) -> Result<Vec<Value>, PluginError> {
    let rows = feature.design_rows().map_err(|e| bad(PANEL, e))?;
    Ok(rows
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let (entry, name, fields) = form(row.kind);
            // The dock can clip the end of the first column. Keep the
            // distinguishing sketch ID visible even for two chamfers.
            let name = match (row.edge_label(), row.kind) {
                (Some(edge), DesignKind::Chamfer) => {
                    let short = if crate::simulation_workspace::english() {
                        "Cham."
                    } else {
                        "Chanf."
                    };
                    format!("{edge} {short}")
                }
                (Some(edge), _) => format!("{edge} {name}"),
                (None, _) => name.to_string(),
            };
            let key = format!("{id}:{i}:{revision}");
            let args = row_params(row, &key);
            let values = fields
                .iter()
                .map(|key| args[*key].as_f64().unwrap().to_string())
                .collect::<Vec<_>>();
            let mm = match row.kind {
                DesignKind::Pocket => format!("{} · R {}", values[0], values[1]),
                DesignKind::Fillet | DesignKind::ThroughRadius => format!("R {}", values[0]),
                _ => values.join(" × "),
            };
            json!({"id":key,"name":format!("{}  {name}",i+1),"mm":mm,"target":row.target,
               "feature":id,"entry":entry,"params":args,"indent":i64::from(i>0)})
        })
        .collect())
}

fn display(rows: &[Value], open: bool) -> Result<(), PluginError> {
    let mut data = Vec::new();
    let multiple = rows
        .first()
        .zip(rows.last())
        .is_some_and(|(a, b)| a["feature"] != b["feature"]);
    for (index, row) in rows.iter().enumerate() {
        let mut cell = |key: &str, value| {
            data.push(Datum {
                path: format!("/operations/{index:08}/{key}"),
                value,
            })
        };
        let mut label = row["name"].as_str().unwrap().to_string();
        if multiple {
            label = format!("#{} · {label}", row["feature"]);
        }
        cell("name", Cell::Text(label));
        cell("mm", Cell::Text(row["mm"].as_str().unwrap().into()));
        cell("id", Cell::Text(row["id"].as_str().unwrap().into()));
        cell("indent", Cell::Integer(row["indent"].as_i64().unwrap()));
    }
    ui::clear_data(PANEL)?;
    ui::set_data(PANEL, &data)?;
    if open {
        ui::show_panel(PANEL, true)?;
    }
    Ok(())
}

// Other modelling commands may also produce bodies outside the editor's
// domain. Keep their transaction independent of this optional view.
pub(super) fn refresh(feature: &NativeFeature, id: u64, revision: &str) {
    if let Ok(items) = rows(feature, id, revision) {
        let _ = display(&items, false);
    }
}

fn inventory(id: Option<u64>) -> Result<Vec<SectionImport>, PluginError> {
    let raw = commands::run("model.body_features", "{}")?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad(PANEL, e))?;
    let timeline = export_timeline()?;
    let mut imports = Vec::new();
    for row in data["bodies"]
        .as_array()
        .ok_or_else(|| bad(PANEL, "Corps indisponibles"))?
    {
        let Some(features) = row["features"].as_array() else {
            continue;
        };
        let Ok((key, f)) = sole_import(features, &timeline) else {
            continue;
        };
        if id.is_some_and(|v| key != v) {
            continue;
        }
        if let Some((import, ())) = verified_import(key, f, |f| {
            f.body().export_step_split_edges().map(|s| (s, ()))
        })? {
            imports.push(import);
        }
    }
    Ok(imports)
}

fn reread() -> Result<String, PluginError> {
    let mut items = Vec::new();
    for import in inventory(None)? {
        items.extend(rows(
            &import.feature,
            import.feature_id,
            &import.reference.revision,
        )?);
    }
    display(&items, true)?;
    Ok(json!({"operations":items}).to_string())
}

fn check_links(feature: &NativeFeature) -> Result<(), PluginError> {
    let raw = commands::run("parameters.list", "{}")?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad(PANEL, e))?;
    let prefix = format!("IGA {} ", feature.uuid());
    let bound = data["parameters"]
        .as_array()
        .ok_or_else(|| bad(PANEL, "Paramètres indisponibles"))?
        .iter()
        .any(|p| {
            p["comment"]
                .as_str()
                .is_some_and(|s| s.starts_with(&prefix))
        });
    if bound {
        return Err(bad(
            PANEL,
            "Cotes publiées. Modifiez les paramètres SolidCraft puis utilisez Actualiser.",
        ));
    }
    Ok(())
}

pub(super) fn command(entry: &str, args: &Value) -> Result<String, PluginError> {
    if entry == "design-tree" {
        return reread();
    }
    let key = args["row"]
        .as_str()
        .ok_or_else(|| bad(PANEL, "Dans Historique, double-cliquez sur une opération."))?;
    let stale = || bad(PANEL, STALE);
    let mut parts = key.split(':');
    let id = parts
        .next()
        .and_then(|s| s.parse::<u64>().ok())
        .ok_or_else(stale)?;
    let index = parts
        .next()
        .and_then(|s| s.parse::<usize>().ok())
        .ok_or_else(stale)?;
    let imports = inventory(Some(id))?;
    let [import] = imports.as_slice() else {
        if entry == "tree-open" {
            return reread();
        }
        return Err(stale());
    };
    if key != format!("{id}:{index}:{}", import.reference.revision) {
        // After undo or tab change a click refreshes the snapshot. Never
        // reinterpret a row index on a different revision or open its form.
        if entry == "tree-open" {
            return reread();
        }
        return Err(stale());
    }
    let records = import.feature.design_rows().map_err(|e| bad(PANEL, e))?;
    let row = records.get(index).ok_or_else(stale)?;
    let (expected, _, fields) = form(row.kind);
    check_links(&import.feature)?;
    if entry == "tree-open" {
        forms::open(expected, &row_params(row, key).to_string())?;
        return Ok("null".into());
    }
    if entry != expected {
        return Err(stale());
    }
    if args.as_object().is_none_or(|o| {
        o.keys()
            .any(|k| k != "row" && !fields.contains(&k.as_str()))
    }) {
        return Err(bad(PANEL, "Paramètre inattendu pour cette opération."));
    }
    let values = fields
        .iter()
        .map(|field| {
            args[*field]
                .as_f64()
                .and_then(quantized)
                .map(|v| v.numerator)
                .ok_or_else(|| bad(field, "Cote positive requise, au nanomètre près."))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if values == row.ticks {
        return Ok(json!({"updated":false}).to_string());
    }
    let mut next = import
        .feature
        .with_design_lengths(index, &values)
        .map_err(|e| bad(PANEL, format!("Rejeu refusé. Géométrie conservée ({e}).")))?;
    bind_feature_identity(&mut next, &import.reference, id)?;
    let (step, revision, _) = publish(&next, Some(id))?;
    commands::run(
        "timeline.edit",
        &json!({"feature":id,"set":{"step":step}}).to_string(),
    )?;
    let _ = commands::run("select.clear", "{}");
    Ok(
        json!({"updated":true,"feature":id,"revision":revision,"uuid":next.uuid(),
              "operations":rows(&next,id,&revision)?})
        .to_string(),
    )
}
