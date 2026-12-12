//! SolidCraft owns expressions and units. Only evaluated lengths reach native replay.
use super::*;
use solidcraft_trivariate::section_patches::dimensions::{dimensions, replay};

pub(super) fn apply(import: &SectionImport, entry: &str) -> Result<String, PluginError> {
    let source = &import.feature;

    let raw = commands::run("parameters.list", "{}")?;
    let host: Value = serde_json::from_str(&raw).map_err(|e| bad("Cotes", e))?;
    let params = host["parameters"]
        .as_array()
        .ok_or_else(|| bad("Cotes", "Liste indisponible"))?;
    let prefix = format!("IGA {} ", source.uuid());
    let bound: Vec<_> = params
        .iter()
        .filter(|p| {
            p["comment"]
                .as_str()
                .is_some_and(|s| s.starts_with(&prefix))
        })
        .collect();
    let guard = entry.starts_with("simulation-");
    if guard && bound.is_empty() {
        return Ok(String::new());
    }
    let dims = dimensions(source).map_err(|e| bad("Cotes", e))?;
    if entry == "publish-dimensions" {
        if !bound.is_empty() {
            return Err(bad(
                "Cotes",
                "Des cotes sont déjà liées à ce corps. Utilisez Actualiser.",
            ));
        }
        for d in &dims {
            if params.iter().any(|p| {
                p["name"]
                    .as_str()
                    .is_some_and(|s| s.eq_ignore_ascii_case(&d.name))
            }) {
                return Err(bad("Cotes", format!("Nom déjà utilisé : {}", d.name)));
            }
            quantized(d.mm).ok_or_else(|| bad("Cotes", "Cote non représentable en nanomètres"))?;
        }
        for d in &dims {
            commands::run("parameters.add",&json!({"name":d.name,"expression":format!("{:.6} mm",d.mm),"unit":"mm","favorite":true,"comment":d.comment}).to_string())?;
        }
        return Ok(json!({"published":dims.len(),"uuid":source.uuid()}).to_string());
    }
    if bound.len() != dims.len() {
        return Err(bad(
            "Cotes",
            "Publiez les cotes du corps. Si la liste est incomplète, vérifiez les commentaires des paramètres.",
        ));
    }
    let mut changes = json!({});
    for d in &dims {
        let matching: Vec<_> = bound.iter().filter(|p| p["comment"] == d.comment).collect();
        let [p] = matching.as_slice() else {
            return Err(bad("Cotes", "Liaison manquante ou ambiguë."));
        };
        if p["source"] != "user"
            || !p["error"].is_null()
            || !matches!(p["unit"].as_str(), Some("mm" | "cm" | "m" | "in" | "ft"))
        {
            return Err(bad("Cotes", format!("Longueur invalide : {}", p["name"])));
        }
        let mm = p["value"]
            .as_f64()
            .ok_or_else(|| bad("Cotes", "Expression invalide"))?;
        let amount = quantized(mm).ok_or_else(|| {
            bad(
                "Cotes",
                format!(
                    "{} doit être positive et exprimable au nanomètre.",
                    p["name"]
                ),
            )
        })?;
        if quantized(d.mm) != Some(amount) {
            changes[&d.key] = if d.key == "height_mm" {
                json!(mm)
            } else {
                json!(amount.numerator)
            };
        }
    }
    if changes == json!({}) {
        return Ok(json!({"updated":false}).to_string());
    }
    if guard {
        return Err(bad(
            "Cotes",
            "Les paramètres ont changé. Cliquez sur Actualiser avant de simuler.",
        ));
    }
    let values =
        solidcraft_trivariate::json::parse(&changes.to_string()).map_err(|e| bad("Cotes", e))?;
    let feature = replay(source, values)
        .map_err(|e| bad("Cotes", format!("Rejeu refusé. Géométrie conservée ({e}).")))?;
    let (step, revision, _) = publish(&feature, Some(import.feature_id))?;
    commands::run(
        "timeline.edit",
        &json!({"feature":import.feature_id,"set":{"step":step}}).to_string(),
    )?;
    Ok(json!({"updated":true,"revision":revision,"uuid":source.uuid(),"parents":feature.body().parents.len()}).to_string())
}
