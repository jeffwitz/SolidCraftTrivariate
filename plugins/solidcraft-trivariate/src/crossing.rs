//! Opt-in desktop. Authenticate the wide native kernel's output without
//! deserializing a potentially very large control lattice in a WASM guest.
use super::*;
use crate::craft::plugin::forms;
use ed25519_dalek::{Signature, VerifyingKey};
use solidcraft_trivariate::{digest::sha256_hex, tolerance::QUANTUM};

const KEY: Option<&str> = option_env!("SCT_CROSSING_PUBLIC_KEY");
const READY: &str = "cross-ready.json";
const REQUEST: &str = "cross-request.json";
const ERROR: &str = "cross-error.json";
const TITLE: &str = "Trivarié partagé";
fn invalid_ticket() -> PluginError {
    bad(
        TITLE,
        "Publication non authentifiée. Conservez la révision actuelle.",
    )
}

fn verify(key: &str, receipt: &Value) -> Result<Value, PluginError> {
    let public =
        VerifyingKey::from_bytes(&decode_hex(key)?.try_into().map_err(|_| invalid_ticket())?)
            .map_err(|_| invalid_ticket())?;
    let text = receipt["payload"].as_str().ok_or_else(invalid_ticket)?;
    let bytes = decode_hex(receipt["signature"].as_str().ok_or_else(invalid_ticket)?)?;
    let signature = Signature::from_slice(&bytes).map_err(|_| invalid_ticket())?;
    public
        .verify_strict(text.as_bytes(), &signature)
        .map_err(|_| invalid_ticket())?;
    serde_json::from_str(text).map_err(|_| invalid_ticket())
}

fn signed(path: &str) -> Result<Option<Value>, PluginError> {
    let Some(key) = KEY else { return Ok(None) };
    simulation::read(path)?.map(|t| verify(key, &t)).transpose()
}

fn stem(r: &FeatureReference) -> Result<String, PluginError> {
    let hex = r
        .revision
        .strip_prefix("sha256:")
        .ok_or_else(invalid_ticket)?;
    if hex.len() != 64 || !hex.bytes().all(|c| c.is_ascii_hexdigit()) {
        return Err(invalid_ticket());
    }
    Ok(format!("cross-{hex}"))
}

fn projection(r: &FeatureReference) -> Result<(Value, String), PluginError> {
    let base = stem(r)?;
    let receipt = signed(&format!("{base}.json"))?.ok_or_else(invalid_ticket)?;
    let parts = receipt["parts"].as_u64().ok_or_else(invalid_ticket)?;
    let mut bytes = Vec::new();
    for i in 0..parts {
        bytes.extend(crate::files::read_file(
            crate::GRANT,
            &format!("{base}-{i}.step"),
        )?);
    }
    if receipt["uuid"] != r.uuid
        || receipt["revision"] != r.revision
        || receipt["step_sha256"] != sha256_hex(&bytes)
    {
        return Err(invalid_ticket());
    }
    Ok((
        receipt,
        String::from_utf8(bytes).map_err(|_| invalid_ticket())?,
    ))
}

pub(super) fn guard(r: &FeatureReference) -> Result<Option<String>, PluginError> {
    if KEY.is_none() || simulation::read(&format!("{}.json", stem(r)?))?.is_none() {
        return Ok(None);
    }
    Ok(Some(projection(r)?.1))
}

struct Current {
    id: u64,
    reference: FeatureReference,
    ticket: Option<Value>,
}
fn current(migration: bool) -> Result<Current, PluginError> {
    let data: Value = serde_json::from_str(&commands::run("model.body_features", "{}")?)
        .map_err(|_| invalid_ticket())?;
    let Some([row]) = data["bodies"].as_array().map(Vec::as_slice) else {
        return Err(bad(TITLE, "Un seul corps natif requis."));
    };
    let timeline = export_timeline()?;
    let (id, feature) = sole_import(
        row["features"].as_array().ok_or_else(invalid_ticket)?,
        &timeline,
    )?;
    let step = feature["step"].as_str().ok_or_else(invalid_ticket)?;
    let model = step_embedded_model(step)?.ok_or_else(invalid_ticket)?;
    let reference = reference_from_json(&model).map_err(|_| invalid_ticket())?;
    if reference.host_feature != Some(id) {
        return Err(invalid_ticket());
    }
    let ticket = if migration {
        verified_import(id, feature, |f| {
            f.body().export_step_split_edges().map(|s| (s, ()))
        })?
        .ok_or_else(invalid_ticket)?;
        None
    } else {
        let (ticket, expected) = projection(&reference)?;
        if step_data(step).is_none() || step_data(step) != step_data(&expected) {
            return Err(invalid_ticket());
        }
        Some(ticket)
    };
    design_tree::unlinked(&reference.uuid)?;
    Ok(Current {
        id,
        reference,
        ticket,
    })
}

fn mismatch() -> PluginError {
    bad(
        TITLE,
        "La frontière SolidCraft ne correspond pas au trivarié. Calcul refusé.",
    )
}

fn matches_host(w: &Value, actual: &Value, tests: &Value) -> Result<(), PluginError> {
    let eps = solidcraft_trivariate::tolerance::host_match(QUANTUM).map_err(|_| mismatch())?;
    let eps = eps.numerator as f64 / eps.denominator as f64;
    let volume = actual["volume_mm3"]
        .as_f64()
        .filter(|v| *v > 0.)
        .ok_or_else(mismatch)?;
    let expected = w["volume"]
        .as_f64()
        .filter(|v| *v > 0.)
        .ok_or_else(mismatch)?;
    let area = actual["area_mm2"]
        .as_f64()
        .filter(|v| *v > 0.)
        .ok_or_else(mismatch)?;
    let n = w["points"].as_array().ok_or_else(mismatch)?.len();
    let samples = tests["results"].as_array().ok_or_else(mismatch)?;
    if n == 0
        || samples.len() != n
        || samples.iter().any(|t| t["class"] != "on")
        || actual["closed"] != true
        || actual["kernel"]["shells"] != 1
        || actual["kernel"]["faces"] != n
        || (volume - expected).abs() > eps * area
    {
        return Err(mismatch());
    }
    for k in ["min", "max"] {
        if distance(vec3(&actual["bbox"][k], TITLE)?, vec3(&w[k], TITLE)?) > eps {
            return Err(mismatch());
        }
    }
    Ok(())
}

pub(super) fn selected(body: &str) -> Result<Option<FeatureReference>, PluginError> {
    if KEY.is_none() {
        return Ok(None);
    }
    let now = current(false)?;
    let controls = &now.ticket.as_ref().ok_or_else(mismatch)?["controls"];
    let data: Value = serde_json::from_str(&commands::run(
        "inspect.measure",
        &json!({"bodies":[body]}).to_string(),
    )?)
    .map_err(|_| mismatch())?;
    let Some([item]) = data["bodies"].as_array().map(Vec::as_slice) else {
        return Err(mismatch());
    };
    let samples: Value = serde_json::from_str(&commands::run(
        "inspect.classify_points",
        &json!({"body":body,"points":controls["points"]}).to_string(),
    )?)
    .map_err(|_| mismatch())?;
    matches_host(controls, item, &samples)?;
    Ok(Some(now.reference))
}

fn operations(ticket: &Value, id: u64) -> Result<Vec<Value>, PluginError> {
    let revision = ticket["revision"].as_str().ok_or_else(invalid_ticket)?;
    ticket["rows"].as_array().ok_or_else(invalid_ticket)?.iter().enumerate().map(|(i,row)|{
        let label=match row["entry"].as_str(){
            Some("tree-height")=>"Extrusion",Some("tree-cut")=>"Coupe latérale",Some("tree-fillet")=>"Congé",Some("tree-chamfer")=>"Chanfrein",_=>return Err(invalid_ticket())};
        let key=format!("{id}:{i}:{revision}");
        let mut args=json!({"row":key});
        let mut values=Vec::new();
        for (field,n) in row["ticks"].as_object().ok_or_else(invalid_ticket)?{
            let length=n.as_u64().ok_or_else(invalid_ticket)? as f64/QUANTUM.denominator as f64;
            values.push(length.to_string());args[field]=json!(length);
        }
        Ok(json!({"id":key,"name":format!("{}  {label}",i+1),"mm":values.join(" × "),"target":row["target"],"feature":id,"entry":row["entry"],"params":args,"indent":i64::from(i>0)}))
    }).collect()
}

fn commit(now: &Current, changes: Value) -> Result<String, PluginError> {
    let r = &now.reference;
    let request = json!({"uuid":r.uuid,"revision":r.revision,"changes":changes});
    let ready = signed(READY)?.filter(|v| v["request"] == request);
    let Some(ready) = ready else {
        if now.ticket.is_none() {
            return Err(invalid_ticket());
        }
        if let Some(err) = simulation::read(ERROR)?.filter(|v| v["request"] == request) {
            return Err(bad(
                TITLE,
                format!("Rejeu refusé. Géométrie conservée : {}", err["error"]),
            ));
        }
        if simulation::read(REQUEST)?.is_none()
            && simulation::read("cross-request.processing")?.is_none()
        {
            simulation::write(REQUEST, &request)?;
        }
        return Ok(json!({"updated":false,"state":"queued","message":"Préparation en cours. Validez de nouveau les mêmes cotes pour appliquer."}).to_string());
    };
    let revision = ready["result"]["revision"]
        .as_str()
        .ok_or_else(invalid_ticket)?;
    let model = reference_json(&r.uuid, revision, Some(now.id));
    let next = reference_from_json(&model).map_err(|_| invalid_ticket())?;
    let (ticket, step) = projection(&next)?;
    if ticket != ready["result"] {
        return Err(invalid_ticket());
    }
    let rows = operations(&ticket, now.id)?;
    let step = embed_model_in_step(&step, &model)?;
    commands::run(
        "timeline.edit",
        &json!({"feature":now.id,"set":{"step":step}}).to_string(),
    )?;
    let _ = commands::run("select.clear", "{}");
    let _ = design_tree::display(&rows, false);
    Ok(json!({"updated":true,"revision":revision,"uuid":r.uuid,"operations":rows}).to_string())
}

pub(super) fn tree(entry: &str, args: &Value) -> Result<String, PluginError> {
    if KEY.is_none() {
        return design_tree::command(entry, args);
    }
    let adopt = entry == "design-tree" && args == &json!({"adopt":true});
    let now = current(adopt)?;
    if adopt {
        return commit(&now, json!({}));
    }
    let rows = operations(now.ticket.as_ref().ok_or_else(invalid_ticket)?, now.id)?;
    if entry == "design-tree" {
        design_tree::display(&rows, true)?;
        return Ok(json!({"operations":rows}).to_string());
    }
    let row = rows
        .iter()
        .find(|r| r["id"] == args["row"])
        .ok_or_else(|| bad(TITLE, "Historique périmé. Relisez la pièce."))?;
    if entry == "tree-open" {
        forms::open(
            row["entry"].as_str().ok_or_else(invalid_ticket)?,
            &row["params"].to_string(),
        )?;
        return Ok("null".into());
    }
    let given = args.as_object().ok_or_else(invalid_ticket)?;
    if row["entry"] != entry
        || row["params"]
            .as_object()
            .is_none_or(|v| !v.keys().eq(given.keys()))
    {
        return Err(invalid_ticket());
    }
    let mut changes = json!({});
    for (name, v) in given {
        if name != "row" {
            let n = v
                .as_f64()
                .and_then(quantized)
                .ok_or_else(|| bad(name, "Cote positive requise, au nanomètre près."))?;
            changes[name] = json!(n.numerator);
        }
    }
    commit(&now, changes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refuse_open_incomplete_or_displaced_host() {
        let bbox = json!({"min":[-1,0,1],"max":[0,1,2]});
        let mut witness = bbox.clone();
        witness["points"] = json!([[0, 0.5, 1.5]]);
        witness["volume"] = json!(1);
        let read = json!({"results":[{"class":"on"}]});
        let shape = json!({"bbox":bbox,"closed":true,"kernel":{"shells":1,"faces":1},
                           "volume_mm3":1,"area_mm2":6});
        assert!(matches_host(&witness, &shape, &read).is_ok());
        for (path, replacement) in [
            ("/closed", json!(false)),
            ("/kernel/shells", json!(2)),
            ("/kernel/faces", json!(0)),
            ("/volume_mm3", json!(0.99)),
            ("/bbox/max/0", json!(1)),
            ("/area_mm2", json!(null)),
        ] {
            let mut changed = shape.clone();
            *changed.pointer_mut(path).unwrap() = replacement;
            assert!(matches_host(&witness, &changed, &read).is_err());
        }
        for probes in [
            json!([]),
            json!([{"class":"inside"}]),
            json!([{"class":"outside"}]),
        ] {
            assert!(matches_host(&witness, &shape, &json!({"results":probes})).is_err());
        }
    }

    #[test]
    fn bind_the_entire_publication() {
        use ed25519_dalek::{Signer, SigningKey};
        fn hex(bytes: &[u8]) -> String {
            bytes.iter().map(|b| format!("{b:02x}")).collect()
        }
        let key = SigningKey::from_bytes(&[3; 32]);
        let public = hex(key.verifying_key().as_bytes());
        let msg = json!({"revision":"original", "rows":[], "parts":1}).to_string();
        let mut record =
            json!({"payload":msg,"signature":hex(&key.sign(msg.as_bytes()).to_bytes())});
        assert_eq!(verify(&public, &record).unwrap()["revision"], "original");
        record["payload"] = json!(msg.replace("original", "changed"));
        assert!(verify(&public, &record).is_err());
    }
}
