//! Desktop study commands. Only semantic feature names cross the solver boundary.
//! The companion holds disposable per-revision UI selections, outside the document.
use super::*;

const REQUEST: &str = "simulation-request.json";
const OPEN: &str = "simulation-open.json";
const STATUS: &str = "simulation-status.json";

pub(super) fn read(path: &str) -> Result<Option<Value>, PluginError> {
    match files::read_file(GRANT, path) {
        Ok(bytes) => serde_json::from_slice(&bytes)
            .map(Some)
            .map_err(|e| bad("Simulation", e)),
        Err(PluginError::InvalidInput(f)) if f.field == "path" && f.reason == "no such file" => {
            Ok(None)
        }
        Err(e) => Err(e),
    }
}

pub(super) fn write(path: &str, value: &Value) -> Result<(), PluginError> {
    files::write_file(
        GRANT,
        path,
        &serde_json::to_vec(value).map_err(|e| bad("Simulation", e))?,
    )
}

fn body_name(params: &Value) -> Result<String, PluginError> {
    let picks = params["target_body"].as_array();
    match picks.map(Vec::as_slice).unwrap_or_default() {
        [] => {
            let raw = commands::run("model.body_features", "{}")?;
            let data: Value = serde_json::from_str(&raw).map_err(|e| bad("Corps", e))?;
            if let Some([row]) = data["bodies"].as_array().map(Vec::as_slice) {
                if let Some(name) = row["body"].as_str() {
                    return Ok(name.to_owned());
                }
            }
        }
        [p] if p["type"] == "body" => {
            if let Some(n) = p["name"].as_str() {
                return Ok(n.to_owned());
            }
        }
        _ => {}
    }
    Err(bad("Corps", "Sélectionnez un seul corps natif."))
}

fn current(body: &str) -> Result<SectionImport, PluginError> {
    section_import(body)?.ok_or_else(|| {
        bad(
            "Corps",
            "Sélectionnez un corps avec un historique volumique natif vérifiable.",
        )
    })
}

fn draft_path(import: &SectionImport) -> String {
    format!("simulation-selection-{}.json", import.reference.uuid)
}

fn draft(import: &SectionImport) -> Result<Value, PluginError> {
    Ok(read(&draft_path(import))?
        .filter(|v| v["revision"] == import.reference.revision)
        .unwrap_or_else(|| json!({"revision":import.reference.revision})))
}

/// The mechanical v1 feature predicate selects every presented face with this
/// owner. Each merged face has homogeneous ownership by the split-shell contract.
/// Compare both complete sets so a pick can never expand to an unpicked face.
fn complete_features(
    owners: &[&str],
    picked: &BTreeSet<usize>,
) -> Result<Vec<String>, PluginError> {
    let mut features = BTreeSet::new();
    for &i in picked {
        let f = owners
            .get(i)
            .ok_or_else(|| bad("Faces", "Face absente de la révision native."))?;
        if f.is_empty() || *f == "*" {
            return Err(bad("Faces", "Identité de conception ambiguë."));
        }
        features.insert(*f);
    }
    let expanded: BTreeSet<_> = owners
        .iter()
        .enumerate()
        .filter(|(_, f)| features.contains(**f))
        .map(|(i, _)| i)
        .collect();
    if picked.is_empty() || *picked != expanded {
        return Err(bad(
            "Faces",
            "Sélectionnez toutes les faces de cette région de conception. Cette sélection partielle élargirait la condition mécanique.",
        ));
    }
    Ok(features.into_iter().map(str::to_owned).collect())
}

fn capture(params: &Value, key: &str) -> Result<Value, PluginError> {
    let items = params["selection"]
        .as_array()
        .ok_or_else(|| bad("Faces", "Sélectionnez les faces du corps natif."))?;
    let body = one_body(items)?;
    let import = current(&body)?;
    let rows = faces(&body)?;
    let native = import.feature.body();
    let map = native
        .split_edge_face_regions()
        .map_err(|e| bad("Faces", e))?;
    let owners: Vec<_> = map
        .iter()
        .map(|&i| native.boundary_regions[i].feature.as_str())
        .collect();
    let host: BTreeSet<_> = rows
        .iter()
        .map(|r| face_ordinal(r.name.as_deref().unwrap_or(""), import.feature_id))
        .collect::<Result<_, _>>()?;
    if rows.len() != owners.len() || !host.into_iter().eq(0..owners.len()) {
        return Err(bad(
            "Faces",
            "La topologie présentée ne correspond pas à la frontière native.",
        ));
    }
    let mut picked = BTreeSet::new();
    for item in items {
        if item["type"] != "face" {
            return Err(bad("Faces", "Sélectionnez uniquement des faces."));
        }
        let row = rows
            .iter()
            .find(|r| Some(r.index) == item["index"].as_u64())
            .ok_or_else(|| bad("Faces", "Face absente du corps courant."))?;
        let name = row
            .name
            .as_deref()
            .ok_or_else(|| bad("Faces", "Face sans identité hôte."))?;
        verify_face_witness(&body, name, point_witness(item)?)?;
        picked.insert(face_ordinal(name, import.feature_id)?);
    }
    let features = complete_features(&owners, &picked)?;
    let mut state = draft(&import)?;
    update_study(&mut state, key, json!(features));
    if key == "loads" {
        let vector = [
            number(params, "traction_x", 0.)?,
            number(params, "traction_y", 0.)?,
            number(params, "traction_z", -1.)?,
        ];
        update_study(&mut state, "traction", json!(vector));
    }
    write(&draft_path(&import), &state)?;
    Ok(
        json!({"message": if key=="supports" {"Encastrement défini."} else {"Faces chargées définies."}, "faces":picked.len(),"features":features}),
    )
}

fn number(params: &Value, key: &str, default: f64) -> Result<f64, PluginError> {
    match params.get(key) {
        None => Ok(default),
        Some(v) => v
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or_else(|| bad(key, "Valeur numérique invalide.")),
    }
}

fn material(params: &Value) -> Result<Value, PluginError> {
    let e = number(params, "young_mpa", 70000.)?;
    let nu = number(params, "poisson", 0.33)?;
    if e <= 0. || nu <= -1. || nu >= 0.5 {
        return Err(bad(
            "Matériau",
            "E doit être positif et ν compris strictement entre −1 et 0,5.",
        ));
    }
    Ok(json!({"young_mpa":e,"poisson":nu}))
}

fn update_study(state: &mut Value, key: &str, value: Value) {
    if state[key] != value {
        state["study_id"] = Value::Null;
        state[key] = value;
    }
}

fn job(params: &Value, state: &Value) -> Result<Value, PluginError> {
    let m = material(&state["material"])?;
    let t = state
        .get("traction")
        .cloned()
        .unwrap_or_else(|| json!([0., 0., -1.]));
    let order = params
        .get("order")
        .map(|v| v.as_u64().unwrap_or(0))
        .unwrap_or(16);
    if !(1..=32).contains(&order) {
        return Err(bad(
            "Quadrature",
            "Choisissez de 1 à 32 points par direction.",
        ));
    }
    let picks = |key: &str| {
        state[key]
            .as_array()
            .filter(|p| !p.is_empty())
            .ok_or_else(|| {
                bad(
                    "Faces",
                    "Définissez l’encastrement et les faces chargées sur la révision courante.",
                )
            })
    };
    let supports = picks("supports")?;
    let loads = picks("loads")?;
    if loads.iter().any(|f| supports.contains(f)) {
        return Err(bad(
            "Faces",
            "Les faces chargées et encastrées doivent être distinctes.",
        ));
    }
    Ok(json!({"schema":"solidcraft_mechanical_job_v1","material":m,
       "formulation":"displacement","order":order,"plan":{"schema":"adaptive_refinement_plan_v1","max_depth":0,"max_cells":1024,"steps":[]},
       "supports":supports.iter().map(|f| json!({"select":{"feature":f},"components":[0,1,2]})).collect::<Vec<_>>(),
       "loads":loads.iter().map(|f| json!({"select":{"feature":f},"vector_mpa":t})).collect::<Vec<_>>() }))
}

/// Explicit cap pair. Never replace a different or partial face selection.
fn fitted_job(params: &Value, state: &Value) -> Result<(Value, u64), PluginError> {
    if params.as_object().is_none_or(|o| {
        o.keys()
            .any(|k| !matches!(k.as_str(), "fitted_level" | "order" | "target_body"))
    }) {
        return Err(bad("THB", "Paramètres inconnus."));
    }
    let level = params
        .get("fitted_level")
        .map_or(Some(3), Value::as_u64)
        .filter(|n| *n <= 3)
        .ok_or_else(|| bad("THB", "Choisissez L0 à L3."))?;
    let q = params
        .get("order")
        .map_or(Some(6), Value::as_u64)
        .filter(|n| matches!(n, 4 | 6))
        .ok_or_else(|| bad("THB", "Quadrature 4 ou 6 requise."))?;
    let mut study = state.clone();
    for (key, cap) in [("supports", "start"), ("loads", "end")] {
        let expected = json!([cap]);
        if study.get(key).is_some_and(|p| p != &expected) {
            return Err(bad(
                "THB",
                "Encastrez la face de départ et chargez la face de fin en totalité.",
            ));
        }
        study[key] = expected;
    }
    let mut job = job(&json!({"order":q}), &study)?;
    job["plan"]["max_cells"] = json!(30_000);
    Ok((job, level))
}

fn signed_request(mut request: Value) -> Value {
    request["study_id"] = json!(solidcraft_trivariate::digest::sha256_hex(
        request.to_string().as_bytes()
    ));
    request
}

fn request(params: &Value, import: &SectionImport, state: &Value) -> Result<Value, PluginError> {
    let engine = params
        .get("engine")
        .and_then(Value::as_str)
        .unwrap_or("rust");
    let field = match engine {
        "rust" => "certified-polynomial-q2-c0",
        "gismo" | "mfem" => "polynomial-q2-c0",
        _ => return Err(bad("Moteur", "Moteur de calcul inconnu.")),
    };
    let h_level = params
        .get("analysis_h_level")
        .and_then(Value::as_u64)
        .unwrap_or(0);
    if params.get("analysis_h_level").is_some() && params["analysis_h_level"].as_u64().is_none() {
        return Err(bad(
            "Raffinement h",
            "Choisissez un niveau entier positif ou nul.",
        ));
    }
    if h_level > 0 && engine != "rust" {
        return Err(bad(
            "Raffinement h",
            "Le raffinement h est actuellement disponible avec le moteur Rust certifié.",
        ));
    }
    let mut request = json!({"uuid":import.reference.uuid,"revision":import.reference.revision,"engine":engine,"field":field,"analysis_h_level":h_level,"job":job(params,state)?});
    if engine == "rust" {
        let auto = match params.get("auto_continuity") {
            None => true,
            Some(v) => v
                .as_bool()
                .ok_or_else(|| bad("Continuité", "Choisissez C¹ automatique ou C⁰."))?,
        };
        request["auto_continuity"] = json!(auto);
    }
    Ok(signed_request(request))
}

fn same_result(status: &Value, reference: &FeatureReference, state: &Value) -> bool {
    state["study_id"].as_str().is_some()
        && status["study_id"] == state["study_id"]
        && status["uuid"] == reference.uuid
        && status["revision"] == reference.revision
}

fn result_not_ready_message(status: &Value, is_current_study: bool) -> String {
    if !is_current_study {
        return "Calculez la révision actuelle avant d’ouvrir ses résultats.".to_owned();
    }

    let phase = status["state"].as_str().unwrap_or("inconnu");
    let detail = status["message"]
        .as_str()
        .filter(|message| !message.trim().is_empty());
    match (phase, detail) {
        ("failed", Some(message)) => format!("Le calcul de cette étude a échoué : {message}"),
        ("failed", None) => "Le calcul de cette étude a échoué sans fournir de détail.".to_owned(),
        ("running", _) => "Le calcul de cette étude est encore en cours.".to_owned(),
        ("queued", _) => "Le calcul de cette étude est en attente de prise en charge.".to_owned(),
        (_, Some(message)) => {
            format!("Aucun résultat n’est disponible pour cette étude (état {phase}) : {message}")
        }
        (_, None) => format!("Aucun résultat n’est disponible pour cette étude (état {phase})."),
    }
}

fn show_study(value: &Value) -> Result<(), PluginError> {
    use crate::craft::plugin::{
        types::{Datum, Value as DisplayValue},
        ui,
    };
    let status = value["message"]
        .as_str()
        .or(value["Message"].as_str())
        .or(value["state"].as_str())
        .unwrap_or("Étude");
    let number = |value: &Value| {
        value
            .as_f64()
            .map(|n| format!("{n:.5e}"))
            .unwrap_or_default()
    };
    let reaction = &value["Réaction (N)"];
    let entries = [
        ("etat", status.to_owned()),
        (
            "moteur",
            value["Moteur"].as_str().unwrap_or_default().to_owned(),
        ),
        ("energie", number(&value["Énergie (N·mm)"])),
        ("rx", number(&reaction[0])),
        ("ry", number(&reaction[1])),
        ("rz", number(&reaction[2])),
    ];
    let data: Vec<_> = entries
        .into_iter()
        .map(|(key, v)| Datum {
            path: format!("/etude/{key}"),
            value: DisplayValue::Text(v),
        })
        .collect();
    ui::set_data("etude", &data)?;
    ui::show_panel("etude", true)
}

pub(crate) fn simulation_command(entry: &str, params: &Value) -> Result<String, PluginError> {
    if entry == "design-tree" || entry.starts_with("tree-") {
        return crossing::tree(entry, params);
    }
    let capture_key = match entry {
        "simulation-support" => Some("supports"),
        "simulation-load" => Some("loads"),
        _ => None,
    };
    if let Some(key) = capture_key {
        let result = capture(params, key)?;
        show_study(&result)?;
        return Ok(result.to_string());
    }
    let body = body_name(params)?;
    let shared = crossing::selected(&body)?;
    let import = if shared.is_some() {
        None
    } else {
        Some(current(&body)?)
    };
    let reference = if let Some(ref import) = import {
        if entry == "publish-dimensions" || entry == "refresh-dimensions" {
            return parameters::apply(import, entry);
        }
        if matches!(entry, "simulation-solve" | "simulation-open") {
            parameters::apply(import, entry)?;
        }
        &import.reference
    } else {
        shared
            .as_ref()
            .ok_or_else(|| bad("Simulation", "Révision absente"))?
    };
    let path = format!("simulation-selection-{}.json", reference.uuid);
    let mut state = read(&path)?
        .filter(|v| v["revision"] == reference.revision)
        .unwrap_or_else(|| json!({"revision":reference.revision}));
    if entry == "simulation-material" {
        let selected = material(params)?;
        update_study(&mut state, "material", selected.clone());
        write(&path, &state)?;
        let result = json!({"message":"Matériau défini.","material":selected});
        show_study(&result)?;
        return Ok(result.to_string());
    }
    let status = read(STATUS)?.ok_or_else(|| {
        bad(
            "Simulation",
            "Le compagnon de simulation est arrêté. Ouvrez SolidCraft avec son lanceur Simulation.",
        )
    })?;
    let result = match entry {
        "simulation-solve" => {
            if status["available"] != true
                || status["state"] == "running"
                || read(REQUEST)?.is_some()
            {
                return Err(bad(
                    "Simulation",
                    "Compagnon indisponible ou calcul déjà en cours.",
                ));
            }
            let req = if status["engines"] == json!(["fitted-thb"]) {
                let (job, level) = fitted_job(params, &state)?;
                signed_request(json!({"uuid":reference.uuid,"revision":reference.revision,
                    "engine":"fitted-thb", "field":"recipe_fitted_thb", "fitted_level":level, "job":job}))
            } else {
                if params.get("fitted_level").is_some() {
                    return Err(bad("THB", "Ouvrez le profil de calcul IGA THB."));
                }
                request(
                    params,
                    import
                        .as_ref()
                        .ok_or_else(|| bad("Simulation", "IGA THB requise"))?,
                    &state,
                )?
            };
            if !status["engines"]
                .as_array()
                .is_some_and(|engines| engines.contains(&req["engine"]))
            {
                return Err(bad(
                    "Moteur",
                    format!(
                        "Le moteur {} est indisponible dans ce profil.",
                        req["engine"]
                    ),
                ));
            }
            state["study_id"] = req["study_id"].clone();
            write(&path, &state)?;
            write(REQUEST, &req)?;
            json!({"message":"Calcul demandé. Consultez État du calcul.","engine":req["engine"],"study_id":req["study_id"]})
        }
        "simulation-status" if same_result(&status, reference, &state) => {
            let mut shown = json!({"state":status["state"],"Moteur":status["engine"],"Message":status["message"]});
            for (key, label) in [
                ("energy_n_mm", "Énergie (N·mm)"),
                ("reactions_n", "Réaction (N)"),
                ("analysis_h_level", "Niveau h"),
                ("fitted_level", "Niveau THB"),
                ("hexes", "Hexaèdres"),
                ("free_dofs", "DDL libres"),
                ("c1_faces", "Interfaces C¹"),
                ("c0_only_faces", "Interfaces C⁰"),
                ("simulation_seconds", "Durée (s)"),
            ] {
                if let Some(value) = status.get(key) {
                    shown[label] = value.clone();
                }
            }
            shown
        }
        "simulation-status"
            if read(REQUEST)?
                .as_ref()
                .is_some_and(|req| same_result(req, reference, &state)) =>
        {
            json!({"state":"queued","message":"Calcul en attente de prise en charge."})
        }
        "simulation-status" => {
            json!({"message":"Aucun résultat actuel pour cette révision et ces conditions.","state":"uncomputed"})
        }
        "simulation-open"
            if same_result(&status, reference, &state) && status["state"] == "complete" =>
        {
            if read(OPEN)?.is_some() {
                return Err(bad("Résultats", "Ouverture déjà demandée."));
            }
            let viewer = params
                .get("viewer")
                .and_then(Value::as_str)
                .unwrap_or("fieldcraft");
            if !matches!(viewer, "fieldcraft" | "paraview") {
                return Err(bad("Résultats", "Post-processeur inconnu."));
            }
            write(
                OPEN,
                &json!({"uuid":reference.uuid,"revision":reference.revision,"study_id":state["study_id"],"viewer":viewer}),
            )?;
            json!({"message":"Ouverture des champs de la solution courante."})
        }
        "simulation-open" => {
            return Err(bad(
                "Résultats",
                result_not_ready_message(&status, same_result(&status, reference, &state)),
            ));
        }
        _ => return Err(bad("Simulation", "Commande inconnue.")),
    };
    show_study(&result)?;
    Ok(result.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fitted_caps_settings_and_identity() {
        let state =
            json!({"material":{"young_mpa":50000.,"poisson":0.28}, "traction":[0.25, 0., -1.]});
        let (j, depth) = fitted_job(&json!({}), &state).unwrap();
        assert_eq!(depth, 3);
        assert_eq!(j["order"], 6);
        assert_eq!(j["material"], state["material"]);
        assert_eq!(j["supports"][0]["select"]["feature"], "start");
        assert_eq!(j["loads"][0]["select"]["feature"], "end");
        assert_eq!(j["loads"][0]["vector_mpa"], state["traction"]);
        for p in [
            json!({"order":5}),
            json!({"fitted_level":4}),
            json!({"engine":"rust"}),
        ] {
            assert!(fitted_job(&p, &state).is_err());
        }
        assert!(fitted_job(&json!({}), &json!({"loads":["end","wall"]})).is_err());
        let digest = |d| signed_request(json!({"job":j,"fitted_level":d}))["study_id"].clone();
        assert_ne!(digest(0), digest(1));
    }

    #[test]
    fn exact_face_sets_across_fifty_permuted_presentations() {
        for seed in 0..50usize {
            let count = 3 + seed % 9;
            let ids: Vec<_> = (0..count)
                .map(|i| format!("feature-{seed}-{}", i % 3))
                .collect();
            let mut owners: Vec<_> = ids.iter().map(String::as_str).collect();
            owners.rotate_left(seed % count);
            if seed % 2 == 0 {
                owners.reverse();
            }
            let selected: BTreeSet<_> = owners
                .iter()
                .enumerate()
                .filter(|(_, name)| **name == owners[0])
                .map(|(i, _)| i)
                .collect();
            assert_eq!(
                complete_features(&owners, &selected).unwrap(),
                vec![owners[0]]
            );
            let mut incomplete = selected;
            incomplete.remove(&0);
            assert!(complete_features(&owners, &incomplete).is_err());
        }
        assert!(complete_features(&["*"], &[0].into()).is_err());
        assert!(complete_features(&["cap"], &[1].into()).is_err());
    }

    #[test]
    fn result_open_reports_the_current_solver_failure() {
        let status = json!({
            "state": "failed",
            "message": "Calcul refusé par rust : uniform h refinement exceeds certified cell budget"
        });
        let message = result_not_ready_message(&status, true);
        assert!(message.contains("a échoué"));
        assert!(message.contains("certified cell budget"));
    }

    #[test]
    fn result_open_distinguishes_stale_and_pending_studies() {
        let status = json!({"state": "queued", "message": "queued"});
        assert_eq!(
            result_not_ready_message(&status, false),
            "Calculez la révision actuelle avant d’ouvrir ses résultats."
        );
        assert!(result_not_ready_message(&status, true).contains("en attente"));
    }

    #[test]
    fn material_loads_and_selections_remain_explicit() {
        let state = json!({"supports":["start"],"loads":["end"],"material":{"young_mpa":87000,"poisson":0.21},"traction":[-2.5,0.,0.8]});
        let p =
            json!({"order":8,"young_mpa":87000,"poisson":0.21,"traction_x":-2.5,"traction_z":0.8});
        let val = job(&p, &state).unwrap();
        assert_eq!(val["material"], json!({"young_mpa":87000.0,"poisson":0.21}));
        assert_eq!(
            val["loads"][0],
            json!({"select":{"feature":"end"},"vector_mpa":[-2.5,0.,0.8]})
        );
        assert_eq!(val["order"], 8);
        for bad in [json!({"order":0}), json!({"order":33})] {
            assert!(job(&bad, &state).is_err());
        }
        assert!(material(&json!({"poisson":0.5})).is_err());
        assert!(material(&json!({"young_mpa":0})).is_err());
        assert!(job(&p, &json!({"supports":["cap"],"loads":["cap"]})).is_err());
        assert!(job(&p, &json!({"supports":["cap"]})).is_err());
    }
}
