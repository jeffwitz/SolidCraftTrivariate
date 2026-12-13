//! Scratch geometry only. Host proxies never authorize a native commit.
use super::*;

pub(super) fn run(entry: &str, params: &Value) -> Result<String, PluginError> {
    match entry {
        "revolve" => {
            let x = params["axis"] == "X";
            let d = params["offset_mm"].as_i64().unwrap_or(0);
            let dir = if x { [1, 0, 0] } else { [0, -1, 0] };
            let origin = if x { [0, d, 0] } else { [d, 0, 0] };
            let mut args = json!({"axis":{"origin":origin,"dir":dir},"angle":params["angle_deg"],"operation":"new"});
            if let Some(id) = params["source_feature_id"].as_u64().filter(|id| *id > 0) {
                args["sketch"] = json!(id);
            }
            commands::scratch("revolve", &args)
        }
        "extrude" => face_extrude::preview(params),
        "fillet" | "chamfer" => {
            let picks = params["selection"]
                .as_array()
                .ok_or_else(|| invalid("selection", "Sélectionnez une arête."))?;
            let mut edges = Vec::new();
            for pick in picks {
                if pick["type"] != "edge" || !pick["index"].is_u64() || !pick["body"].is_string() {
                    return Err(invalid(
                        "selection",
                        "L’aperçu requiert des arêtes identifiées.",
                    ));
                }
                edges.push(json!({"body":pick["body"],"index":pick["index"]}));
            }
            if params["whole_cap_contour"] == true {
                edges = ribbon::preview_contour(picks)?;
            }
            let mut p = json!({"edges":edges,"tangent_chain":false});
            if entry == "fillet" {
                p["radius"] = json!(params["radius_mm"].as_f64().unwrap_or(0.25));
            } else {
                p["distance"] = json!(params["distance_mm"].as_f64().unwrap_or(0.25));
                if let Some(other) = second(params)? {
                    p["distance2"] = json!(other);
                    if params["flip"] == true {
                        let first = p["distance"].take();
                        p["distance"] = json!(other);
                        p["distance2"] = first;
                    }
                }
            }
            commands::scratch(entry, &p)
        }
        _ => Ok(json!({"preview":true,"applied":false}).to_string()),
    }
}
pub(super) fn second(params: &Value) -> Result<Option<f64>, PluginError> {
    match params.get("distance2_mm") {
        None => Ok(None),
        Some(n) => match n.as_f64() {
            Some(0.) => Ok(None),
            Some(v) if v.is_finite() && v > 0. => Ok(Some(v)),
            _ => Err(invalid("distance2_mm", "Seconde distance invalide.")),
        },
    }
}
