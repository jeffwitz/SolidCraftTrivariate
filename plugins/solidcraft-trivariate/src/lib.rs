wit_bindgen::generate!({ path: "wit", world: "command-plugin" });

use craft::plugin::files;
use craft::plugin::types::{FieldFailure, PluginError};
use solidcraft_trivariate::section_patches::REFERENCE_SCHEMA;
mod bundle;
mod commands;
use exports::craft::plugin::entry::Guest;
use serde_json::{Value, json};

const GRANT: &str = "companion";
const SNAPSHOT_NAME: &str = "timeline.json";
const DESCRIPTOR_SCHEMA: &str = "solidcraft_sketch_preview_v1";
const MAX_DESCRIPTOR_BYTES: usize = 1_048_576;
const NON_DESIGN_TIMELINE_OMISSIONS: &[&str] = &["the Home view"];

mod face_extrude;
mod face_spline;
mod fieldcraft_bridge;
mod preview;
mod ribbon;
mod simulation_workspace;

struct Plugin;

impl Guest for Plugin {
    fn execute(entry: String, params: String) -> Result<String, PluginError> {
        // This read-only change listener has no host command or file authority.
        if entry == "simulation-clear" {
            // SolidCraft permits set-data only for listener panel updates.
            simulation_workspace::clear_study()?;
            return Ok("null".to_owned());
        }
        let params: Value = serde_json::from_str(&params).map_err(|e| invalid("params", e))?;
        // The scratch preview cannot read document snapshots or update companion files.
        // Keep native edits and their persisted operands together on Apply.
        let mode = commands::run("plugin.preview", "{}")?;
        let mode: Value = serde_json::from_str(&mode).map_err(|e| invalid("preview", e))?;
        if mode["preview"] == true {
            return preview::run(&entry, &params);
        }
        match entry.as_str() {
            "drill" | "boolean" | "chamfer" | "fillet" => ribbon::apply(&entry, &params),
            "snapshot-timeline" => snapshot_timeline(&params),
            "show-sketch-stage" => set_sketch_stage(&params, true),
            "hide-sketch-stage" => set_sketch_stage(&params, false),
            "insert-result" => insert_result(),
            "revolve" => face_extrude::revolve(&params),
            "extrude" => face_extrude::run(&params),
            "extrude-active-sketch" => extrude_active_sketch(&params),
            "extrude-active-timeline" => extrude_active_timeline(),
            "build-recipe" => build_recipe(&params),
            "publish-dimensions" | "refresh-dimensions" | "design-tree" => {
                ribbon::simulation_command(&entry, &params)
            }
            entry if entry.starts_with("tree-") => ribbon::simulation_command(entry, &params),
            entry if entry.starts_with("simulation-") => ribbon::simulation_command(entry, &params),
            "fieldcraft-iga-solve-display" => fieldcraft_bridge::queue(&params),
            "fieldcraft-iga-status" => fieldcraft_bridge::status(),
            _ => Err(invalid("entry", format!("unknown entry `{entry}`"))),
        }
    }
}

fn export_timeline() -> Result<Value, PluginError> {
    let raw = commands::run("timeline.export_script", "{}")?;
    let export: Value = serde_json::from_str(&raw).map_err(|e| invalid("timeline", e))?;
    validate_timeline_export(&export)?;
    Ok(export)
}

fn validate_timeline_export(export: &Value) -> Result<(), PluginError> {
    if let Some(omitted) = export.get("omitted") {
        let items = omitted
            .as_array()
            .ok_or_else(|| invalid("timeline", "host returned an invalid omitted-content list"))?;
        let unhandled = items
            .iter()
            .filter(|item| {
                item.as_str()
                    .map_or(true, |name| !NON_DESIGN_TIMELINE_OMISSIONS.contains(&name))
            })
            .map(|item| item.as_str().unwrap_or("<non-string omission>"))
            .collect::<Vec<_>>();
        if !unhandled.is_empty() {
            return Err(invalid(
                "timeline",
                format!(
                    "the native companion cannot snapshot omitted design content: {}",
                    unhandled.join(", ")
                ),
            ));
        }
    }
    if export.get("script").is_none() {
        return Err(invalid("timeline", "host export did not return a script"));
    }
    Ok(())
}

enum Evidence {
    Contacts(String),
    Transition { changes: String, vertices: String },
}

struct Candidate {
    info: Value,
    net: String,
    step: String,
    evidence: Option<Evidence>,
}

impl Candidate {
    fn prepare(self, raw: &str) -> Result<bundle::Bundle, String> {
        match self.evidence {
            None => bundle::Bundle::prepare(self.info, self.net, self.step, raw),
            Some(Evidence::Contacts(records)) => {
                bundle::Bundle::with_contacts(self.info, &self.net, &self.step, &records, raw)
            }
            Some(Evidence::Transition { changes, vertices }) => bundle::Bundle::with_transition(
                self.info, &self.net, &self.step, &changes, &vertices, raw,
            ),
        }
    }
}

/// Keep the placed candidate separate from the current host operand.
/// Do not publish a displaced shape without the full contact record.
fn placed_candidate(raw: &str, review: bool) -> Result<Candidate, String> {
    use solidcraft_trivariate::{
        json::parse,
        section_patches::solidcraft_columns::{Construction, FinishRoute, GeometryReview},
    };
    let export = parse(raw)?;
    let plan = Construction::plan(&export)?;
    let (route, bound) = plan.description();
    let joints = plan.sketch_joints()?;
    let plane = match &plan {
        Construction::Columns { frame, .. } => Some(frame.local(["X", "Y", "Z"])),
        Construction::Spatial(_) => None,
    };
    let review = if review {
        plan.review_geometry()?
    } else {
        GeometryReview::Primary(plan.place()?, Vec::new())
    };
    let mut result = json!({"construction":route, "profile_bound_mm":bound});
    let ratio = |a: solidcraft_trivariate::constraint_system::Ratio| {
        format!("{}/{}", a.numerator(), a.denominator())
    };
    let mut rails = vec![];
    let contacts = review.contact_evidence(joints);
    if !contacts.items()?.is_empty() || matches!(review, GeometryReview::Transition(_)) {
        result["sketch_contacts"] = serde_json::from_str(&contacts.to_string())
            .map_err(|_| "invalid sketch contact evidence")?;
    }
    let (candidate, finish, isolated, evidence) = match review {
        GeometryReview::Primary(placed, records) => {
            let evidence = if let Some(maximum) = records.iter().map(|r| &r.bound_mm2).max() {
                result["displaced_contacts"] = json!(records.len());
                result["contact_bound_mm2"] = json!(maximum.to_string());
                Some(Evidence::Contacts(
                    solidcraft_trivariate::section_patches::columns::contact_record(&records),
                ))
            } else {
                None
            };
            (placed.body, placed.route, placed.layer_contacts, evidence)
        }
        GeometryReview::Transition(trial) => {
            result["construction"] = json!("column_transition");
            result["profile_bound_mm"] =
                json!(trial.profile_bound_mm.as_ref().map(ToString::to_string));
            for line in &trial.rails {
                rails.push(json!({"parent":line.parent,"axis":line.axis,"ends":line.ends.map(|v| v.map(ratio)),"domain":line.domain.map(|r| r.map(ratio))}));
            }
            result["displaced_contacts"] = json!(trial.changes.len());
            result["contact_bound_mm2"] =
                json!(trial.maximum_movement_squared().map(|q| q.to_string()));
            let files = Evidence::Transition {
                changes: trial.change_record(),
                vertices: if rails.is_empty() {
                    format!("{:?}", trial.isolated)
                } else {
                    format!("{:?}\nContact rails\n{:?}", trial.isolated, trial.rails)
                },
            };
            (
                trial.body,
                FinishRoute::Sharp,
                Some(trial.isolated),
                Some(files),
            )
        }
    };
    if evidence.is_some() {
        result["contact_axes"] = json!(plane.ok_or("missing contact frame")?);
    }
    candidate.validate_interface_orientation()?;
    let step = candidate.export_step_wide()?;
    let contacts = isolated.as_deref();
    let regularity = match contacts {
        _ if !rails.is_empty() => "simple_contact_rails",
        Some([]) => "strict",
        Some(_) => "isolated_simple_vertices",
        None => "constructor_specific",
    };
    let vertices = contacts.map(|items| items.iter().map(|v| {
        json!({"parent":v.parent, "point":v.point.map(ratio), "domain":v.domain.map(|r| r.map(ratio))})
    }).collect::<Vec<_>>());
    result["parents"] = json!(candidate.parents.len());
    result["floor_finishes"] = json!(finish != FinishRoute::Sharp);
    result["finish_route"] = json!(finish.label());
    result["analysis_copy"] = json!(evidence.is_some() || finish == FinishRoute::Layers);
    result["body_status"] = json!("native");
    result["scope"] = json!("companion");
    result["cad_operand_updated"] = json!(false);
    result["map_regularity"] = json!(regularity);
    result["singular_span_vertices"] = json!(vertices);
    if !rails.is_empty() {
        result["singular_span_rails"] = json!(rails);
    }
    result["host_verified"] = json!(false);
    result["analysis_admitted"] = json!(false);
    Ok(Candidate {
        info: result,
        net: candidate.to_json().to_string(),
        step,
        evidence,
    })
}

fn review_requested(params: &Value) -> Result<bool, PluginError> {
    let Some(value) = params.get("review_contacts") else {
        // A missing switch is the normal command. Keep the explicit
        // lower-level exports and the snapshot-only request strict.
        return Ok(params.get("build_placed").is_none() && params["build_columns"] != true);
    };
    let review = value
        .as_bool()
        .ok_or_else(|| invalid("timeline", "review_contacts must be a boolean"))?;
    if review && (params["build_placed"] == true || params["build_columns"] == true) {
        return Err(invalid(
            "timeline",
            "choose either intersection review or a strict export",
        ));
    }
    Ok(review)
}

/// Never edit the model or install an analysis partition as its operand.
/// Publish the exact source last. A reader must match it to the active
/// history before reusing a previous result.
fn snapshot_timeline(params: &Value) -> Result<String, PluginError> {
    let review = review_requested(params)?;
    let strict = params["build_placed"] == true;
    if params["build_columns"] == true {
        if strict {
            return Err(invalid("timeline", "select only one column builder"));
        }
        return build_column_timeline();
    }
    let raw = commands::run("timeline.export_script", "{}")?;
    let export: Value = serde_json::from_str(&raw).map_err(|e| invalid("timeline", e))?;
    validate_timeline_export(&export)?;
    // Keep the original standalone timeline for ordinary invocations,
    // including the host-only status on an unsupported operation.
    let requested = strict || params["review_contacts"] == true;
    let mut reply = if requested {
        json!({})
    } else {
        save_snapshot(&export)?
    };
    if !review && params["build_placed"] == false {
        return Ok(reply.to_string());
    }
    match placed_candidate(&raw, review).and_then(|c| c.prepare(&raw)) {
        Ok(bundle) => {
            let data = bundle.publish()?;
            reply
                .as_object_mut()
                .unwrap()
                .extend(data.as_object().unwrap().clone());
        }
        Err(e) if requested => return Err(invalid("native construction", e)),
        Err(reason) => {
            reply["body_status"] = json!("host only");
            reply["reason"] = json!(reason);
            reply["host_verified"] = json!(false);
            reply["analysis_admitted"] = json!(false);
        }
    }
    if !strict {
        simulation_workspace::show_geometry(&reply)?;
    }
    Ok(reply.to_string())
}

/// Export a candidate without editing the host body or the native operand.
fn build_column_timeline() -> Result<String, PluginError> {
    use solidcraft_trivariate::{
        json::parse,
        section_patches::{columns::layered_section, solidcraft_columns::timeline_with_enclosure},
    };
    let raw = commands::run("timeline.export_script", "{}")?;
    let export = parse(&raw).map_err(|e| invalid("timeline", e))?;
    let (recipe, bound) = timeline_with_enclosure(&export).map_err(|e| invalid("timeline", e))?;
    let answer = layered_section(&recipe).map_err(|e| invalid("columns", e))?;
    let step = answer
        .body
        .export_step_split_edges()
        .map_err(|e| invalid("step", e))?;
    let body = answer.body.to_json().to_string();
    let recipe = recipe.to_string();
    files::write_file(GRANT, "columns.recipe.json", recipe.as_bytes())?;
    files::write_file(GRANT, "columns.body.json", body.as_bytes())?;
    files::write_file(GRANT, "columns.step", step.as_bytes())?;
    Ok(json!({
        "recipe": "columns.recipe.json", "body": "columns.body.json", "step": "columns.step",
        "profile_bound_mm":bound.map(|v| v.to_string()),
        "parents": answer.body.parents.len(), "host_verified": false, "analysis_admitted": false
    })
    .to_string())
}

fn save_snapshot(export: &Value) -> Result<Value, PluginError> {
    let script = export
        .get("script")
        .ok_or_else(|| invalid("timeline", "host export did not return a script"))?;
    let output = json!({
        "schema": "solidcraft_trivariate_timeline_v1",
        "source": "SolidCraft timeline.export_script",
        "steps": export.get("steps").cloned().unwrap_or(Value::Null),
        "omitted": export.get("omitted").cloned().unwrap_or_else(|| json!([])),
        "script": script,
    });
    let bytes = serde_json::to_vec_pretty(&output).map_err(|e| invalid("timeline", e))?;
    files::write_file(GRANT, SNAPSHOT_NAME, &bytes)?;
    Ok(
        json!({"path": SNAPSHOT_NAME, "bytes": bytes.len(), "steps": output["steps"], "omitted": output["omitted"]}),
    )
}

fn set_sketch_stage(params: &Value, visible: bool) -> Result<String, PluginError> {
    let path = params
        .get("descriptor")
        .and_then(Value::as_str)
        .unwrap_or("partition.json");
    validate_leaf_name(path)?;
    let requested_source_id = params
        .get("source_feature_id")
        .and_then(Value::as_u64)
        .unwrap_or(1);
    let (mut descriptor, generated) = match files::read_file(GRANT, path) {
        Ok(bytes) => {
            if bytes.len() > MAX_DESCRIPTOR_BYTES {
                return Err(invalid("descriptor", "descriptor exceeds 1 MiB"));
            }
            (
                serde_json::from_slice(&bytes).map_err(|e| invalid("descriptor", e))?,
                false,
            )
        }
        Err(PluginError::InvalidInput(f)) if f.field == "path" && f.reason == "no such file" => {
            if !visible {
                return Ok(json!({"visible": false, "installed": false}).to_string());
            }
            (make_native_descriptor(requested_source_id)?, true)
        }
        Err(error) => return Err(error),
    };
    if descriptor.get("schema").and_then(Value::as_str) != Some(DESCRIPTOR_SCHEMA) {
        return Err(invalid(
            "descriptor",
            format!("expected schema `{DESCRIPTOR_SCHEMA}`"),
        ));
    }
    let source_id = descriptor
        .get("source_feature_id")
        .and_then(Value::as_u64)
        .ok_or_else(|| {
            invalid(
                "descriptor",
                "source_feature_id must be an unsigned feature id",
            )
        })?;
    let source_feature = descriptor
        .get("source_feature")
        .ok_or_else(|| invalid("descriptor", "source_feature is missing"))?;
    let source_script = descriptor
        .get("source_script")
        .ok_or_else(|| invalid("descriptor", "source_script is missing"))?;
    let preview_feature = descriptor
        .get("feature")
        .and_then(Value::as_object)
        .ok_or_else(|| {
            invalid(
                "descriptor",
                "feature must be a native sketch feature object",
            )
        })?;
    if preview_feature.get("type").and_then(Value::as_str) != Some("sketch") {
        return Err(invalid(
            "descriptor",
            "preview feature must have type `sketch`",
        ));
    }
    validate_construction_wire(preview_feature)?;
    if source_feature.get("id").and_then(Value::as_u64) != Some(source_id) {
        return Err(invalid(
            "descriptor",
            "source_feature id does not match source_feature_id",
        ));
    }
    if preview_feature.get("id").and_then(Value::as_u64).is_none()
        || preview_feature.get("name").and_then(Value::as_str)
            != Some(format!("SCT Partition {source_id}").as_str())
    {
        return Err(invalid(
            "descriptor",
            "preview sketch must have the native name `SCT Partition <source_feature_id>` and an assigned feature id",
        ));
    }

    let current_export = export_timeline()?;
    let mut current_script = current_export
        .get("script")
        .cloned()
        .ok_or_else(|| invalid("timeline", "host export did not return a script"))?;
    let installed_id = descriptor
        .get("installed_feature_id")
        .and_then(Value::as_u64);
    if let Some(id) = installed_id {
        if descriptor["feature"].get("id").and_then(Value::as_u64) != Some(id)
            || !script_has_feature(&current_script, id, &descriptor["feature"])
        {
            return Err(invalid(
                "descriptor",
                "the installed preview sketch no longer matches its descriptor",
            ));
        }
        strip_installed_feature(&mut current_script, id);
    }
    if &current_script != source_script {
        return Err(invalid(
            "descriptor",
            "descriptor source does not match the active SolidCraft timeline; refresh the snapshot and rebuild the preview",
        ));
    }
    if !script_has_feature(source_script, source_id, source_feature) {
        return Err(invalid(
            "descriptor",
            "source feature is not present in the recorded source timeline",
        ));
    }
    let descriptor_source = solidcraft_trivariate::json::parse(&source_script.to_string())
        .map_err(|e| invalid("descriptor", e))?;
    let expected_native = solidcraft_trivariate::solidcraft_preview::descriptor(
        &descriptor_source,
        u32::try_from(source_id)
            .map_err(|_| invalid("descriptor", "source feature id is too large"))?,
    )
    .map_err(|e| invalid("descriptor", e))?;
    let expected_native: Value =
        serde_json::from_str(&expected_native.to_string()).map_err(|e| invalid("descriptor", e))?;
    if expected_native.get("feature") != descriptor.get("feature")
        || expected_native.get("internal_edges") != descriptor.get("internal_edges")
    {
        return Err(invalid(
            "descriptor",
            "preview construction wires do not match the native reconstruction of the recorded source sketch",
        ));
    }

    let id = match installed_id {
        Some(id) => id,
        None if visible => {
            let reply = commands::run(
                "timeline.add",
                &json!({"feature": descriptor["feature"]}).to_string(),
            )?;
            let result: Value =
                serde_json::from_str(&reply).map_err(|e| invalid("timeline.add", e))?;
            let id = result
                .get("feature")
                .and_then(Value::as_u64)
                .ok_or_else(|| {
                    invalid(
                        "timeline.add",
                        "host did not return the new sketch feature id",
                    )
                })?;
            if descriptor["feature"].get("id").and_then(Value::as_u64) != Some(id) {
                return Err(invalid(
                    "timeline.add",
                    "host assigned a different feature id than the companion descriptor",
                ));
            }
            descriptor["installed_feature_id"] = json!(id);
            id
        }
        None => return Ok(json!({"visible": false, "installed": false}).to_string()),
    };

    commands::run(
        "browser.visibility",
        &json!({"visible": visible, "items": [id]}).to_string(),
    )?;
    if visible && (installed_id.is_none() || generated) {
        let updated =
            serde_json::to_vec_pretty(&descriptor).map_err(|e| invalid("descriptor", e))?;
        files::write_file(GRANT, path, &updated)?;
    }
    Ok(json!({"visible": visible, "installed": true, "sketch_feature_id": id, "source_feature_id": source_id}).to_string())
}

fn insert_result() -> Result<String, PluginError> {
    let bytes = files::read_file(GRANT, "result.step")?;
    let step = std::str::from_utf8(&bytes).map_err(|e| invalid("result.step", e))?;
    if let Some(model) = ribbon::step_embedded_model(step)? {
        return insert_step_content_with_model(step, &model);
    }
    // Older companion folders stored the source recipe beside the unmarked STEP.
    let bytes = files::read_file(GRANT, "recipe.json")?;
    let recipe = solidcraft_trivariate::json::parse(
        std::str::from_utf8(&bytes).map_err(|e| invalid("recipe", e))?,
    )
    .map_err(|e| invalid("recipe", e))?;
    let model =
        solidcraft_trivariate::interchange::build(&recipe).map_err(|e| invalid("recipe", e))?;
    insert_step_content_with_model(step, &model)
}

fn next_feature_id(export: &Value) -> Result<u64, PluginError> {
    export
        .pointer("/script/commands")
        .and_then(Value::as_array)
        .ok_or_else(|| invalid("timeline", "host export did not return script commands"))?
        .iter()
        .filter_map(|command| {
            command
                .pointer("/params/feature/id")
                .and_then(Value::as_u64)
        })
        .max()
        .unwrap_or(0)
        .checked_add(1)
        .ok_or_else(|| invalid("timeline", "feature id space is exhausted"))
}

fn insert_step_content_with_model(
    step: &str,
    model: &solidcraft_trivariate::json::Json,
) -> Result<String, PluginError> {
    let export = export_timeline()?;
    let next_id = next_feature_id(&export)?;
    let step = if ribbon::step_embedded_model(step)?.is_some() {
        step.to_owned()
    } else {
        ribbon::embed_model_in_step(step, model)?
    };
    let name = "Native trivariate";
    let feature = json!({
        "type": "import",
        "name": name,
        "file": "result.step",
        "step": step,
        "id": next_id,
        "suppressed": false
    });

    let reply = commands::run("timeline.add", &json!({"feature": feature}).to_string())?;
    let result: Value = serde_json::from_str(&reply).map_err(|e| invalid("timeline.add", e))?;
    if result.get("feature").and_then(Value::as_u64) != Some(next_id) {
        return Err(invalid(
            "timeline.add",
            "host did not confirm the imported result feature id",
        ));
    }
    store_trivariate_model(next_id, model)?;
    commands::run(
        "view.visual_style",
        &json!({"style": "shaded_with_edges"}).to_string(),
    )?;
    Ok(json!({"feature_id": next_id, "name": name}).to_string())
}

fn store_trivariate_model(
    feature_id: u64,
    model: &solidcraft_trivariate::json::Json,
) -> Result<(), PluginError> {
    let path = format!("trivariate-model-{feature_id}.json");
    files::write_file(GRANT, &path, model.to_string().as_bytes())
}

fn make_native_descriptor(source_id: u64) -> Result<Value, PluginError> {
    let mut export = export_timeline()?;
    let source_id_u32 = u32::try_from(source_id)
        .map_err(|_| invalid("source_feature_id", "feature id is too large"))?;
    let mut existing = None;
    if let Some(steps) = export
        .pointer_mut("/script/commands")
        .and_then(Value::as_array_mut)
    {
        let matches = steps
            .iter()
            .enumerate()
            .filter(|(_, step)| {
                step.get("command").and_then(Value::as_str) == Some("timeline.add")
                    && step.pointer("/params/feature/name").and_then(Value::as_str)
                        == Some(format!("SCT Partition {source_id}").as_str())
            })
            .map(|(index, step)| (index, step.pointer("/params/feature").cloned()))
            .collect::<Vec<_>>();
        if matches.len() > 1 {
            return Err(invalid(
                "descriptor",
                "multiple generated partition sketches are present",
            ));
        }
        if let Some((index, Some(feature))) = matches.into_iter().next() {
            let id = feature.get("id").and_then(Value::as_u64).ok_or_else(|| {
                invalid("descriptor", "generated partition sketch has no feature id")
            })?;
            steps.remove(index);
            existing = Some((id, feature));
        }
    }
    let input = solidcraft_trivariate::json::parse(&export.to_string())
        .map_err(|e| invalid("timeline", e))?;
    let native = solidcraft_trivariate::solidcraft_preview::descriptor(&input, source_id_u32)
        .map_err(|e| invalid("source_feature_id", e))?;
    let mut descriptor: Value =
        serde_json::from_str(&native.to_string()).map_err(|e| invalid("descriptor", e))?;
    if let Some((id, feature)) = existing {
        if descriptor.get("feature") != Some(&feature) {
            return Err(invalid(
                "descriptor",
                "existing partition sketch does not match the native preview reconstruction",
            ));
        }
        descriptor["installed_feature_id"] = json!(id);
    }
    Ok(descriptor)
}

fn extrude_active_sketch(params: &Value) -> Result<String, PluginError> {
    let source_id = params
        .get("source_feature_id")
        .and_then(Value::as_u64)
        .unwrap_or(1);
    let source_id = u32::try_from(source_id)
        .map_err(|_| invalid("source_feature_id", "feature id is too large"))?;
    let height = params
        .get("height_mm")
        .and_then(Value::as_i64)
        .unwrap_or(12);
    let height = i32::try_from(height)
        .map_err(|_| invalid("height_mm", "height must be an integer from 1 to 64 mm"))?;
    if !(1..=64).contains(&height) {
        return Err(invalid(
            "height_mm",
            "height must be an integer from 1 to 64 mm",
        ));
    }
    let export = export_timeline()?;
    let input = solidcraft_trivariate::json::parse(&export.to_string())
        .map_err(|e| invalid("timeline", e))?;
    extrude_sketch(&input, source_id, height)
}

fn extrude_active_timeline() -> Result<String, PluginError> {
    let export = export_timeline()?;
    let input = solidcraft_trivariate::json::parse(&export.to_string())
        .map_err(|e| invalid("timeline", e))?;
    let model = solidcraft_trivariate::solidcraft_polygon::extrude_preview(&input)
        .map_err(|e| invalid("timeline", e))?;
    insert_audited_model(&model)
}

fn build_recipe(params: &Value) -> Result<String, PluginError> {
    let path = params
        .get("recipe")
        .and_then(Value::as_str)
        .unwrap_or("recipe.json");
    validate_leaf_name(path)?;
    let bytes = files::read_file(GRANT, path)?;
    if bytes.len() > MAX_DESCRIPTOR_BYTES {
        return Err(invalid("recipe", "recipe exceeds 1 MiB"));
    }
    let mut source: Value = serde_json::from_slice(&bytes).map_err(|e| invalid("recipe", e))?;
    let operation = params
        .get("operation")
        .and_then(Value::as_str)
        .unwrap_or("from_recipe");
    match operation {
        "from_recipe" => {}
        "union" | "intersection" | "a_minus_b" | "b_minus_a" => {
            if source.get("family").and_then(Value::as_str) != Some("box_cylinder_boolean_suite_v1")
            {
                return Err(invalid(
                    "operation",
                    "operation overrides require family `box_cylinder_boolean_suite_v1`; no feature was added",
                ));
            }
            source["operation"] = json!(operation);
        }
        _ => {
            return Err(invalid(
                "operation",
                "choose from_recipe, union, intersection, a_minus_b or b_minus_a",
            ));
        }
    }
    let recipe = solidcraft_trivariate::json::parse(&source.to_string())
        .map_err(|e| invalid("recipe", e))?;
    let rim = params.get("rim").and_then(Value::as_str).unwrap_or("sharp");
    // Section recipes: ring planner (conforming certified body, section
    // history for later edge treatments); the legacy builder only when the
    // ring planner refuses, with the refusal reported.
    let planner = params
        .get("planner")
        .and_then(Value::as_str)
        .unwrap_or("rings");
    if !matches!(planner, "rings" | "legacy") {
        return Err(invalid("planner", "choose rings or legacy"));
    }
    let mut planner_refusal = None;
    if planner == "rings"
        && source.get("family").and_then(Value::as_str) == Some("sketch_layers_v2")
        && rim == "sharp"
    {
        match insert_section_history(&recipe)? {
            Ok(mut result) => {
                result["rim"] = json!(rim);
                return Ok(result.to_string());
            }
            Err(e) => planner_refusal = Some(e),
        }
    }
    let model =
        solidcraft_trivariate::interchange::build(&recipe).map_err(|e| match planner_refusal {
            Some(refusal) => invalid(
                "recipe",
                format!("ring planner refused ({refusal}); legacy builder refused ({e})"),
            ),
            None => invalid("recipe", e),
        })?;
    let (model, step) = match rim {
        "sharp" => {
            audit_model(&model)?;
            let step = solidcraft_trivariate::step_boundary::export_step(&model)
                .map_err(|e| invalid("model", e))?;
            (model, step)
        }
        "chamfer" | "fillet" => {
            let treated = solidcraft_trivariate::fieldcraft_rims::construct(&model, rim)
                .map_err(|e| invalid("rim", e))?;
            let step = solidcraft_trivariate::fieldcraft_rims::export_step(&model, rim)
                .map_err(|e| invalid("rim", e))?;
            (treated, step)
        }
        _ => return Err(invalid("rim", "choose sharp, chamfer or fillet")),
    };
    let marked = ribbon::embed_model_in_step(&step, &model)?;
    files::write_file(GRANT, "result.step", marked.as_bytes())?;
    let inserted = insert_step_content_with_model(&marked, &model)?;
    let mut result: Value =
        serde_json::from_str(&inserted).map_err(|e| invalid("timeline.add", e))?;
    result["rim"] = json!(rim);
    if let Some(refusal) = planner_refusal {
        result["planner"] = json!("legacy");
        result["ring_planner_refusal"] = json!(refusal);
    }
    Ok(result.to_string())
}

/// Build a `sketch_layers_v2` recipe with the ring planner and insert the
/// body of a new native feature (sidecar revision, reference in the STEP); `Ok(Err(refusal))` when the ring planner
/// refuses (nothing inserted).
fn insert_section_history(
    recipe: &solidcraft_trivariate::json::Json,
) -> Result<Result<Value, &'static str>, PluginError> {
    let (step, model) = match ribbon::new_feature_step(recipe)? {
        Ok(published) => published,
        Err(refusal) => return Ok(Err(refusal)),
    };
    files::write_file(GRANT, "result.step", step.as_bytes())?;
    let inserted = insert_step_content_with_model(&step, &model)
        .map_err(|e| invalid("ring_planner", format!("insertion: {e:?}")))?;
    let mut result: Value =
        serde_json::from_str(&inserted).map_err(|e| invalid("timeline.add", e))?;
    result["planner"] = json!("rings");
    result["body_status"] = json!("native");
    result["kernel"] = json!("trivariate");
    result["operand_schema"] = json!(REFERENCE_SCHEMA);
    Ok(Ok(result))
}

/// Extrude a source sketch: ring planner with the sketch curve ids as
/// entity lineage; the legacy polygon builder only when it refuses.
fn extrude_sketch(
    input: &solidcraft_trivariate::json::Json,
    source_id: u32,
    height: i32,
) -> Result<String, PluginError> {
    let mut refusal = None;
    match solidcraft_trivariate::solidcraft_polygon::source_sketch_recipe(input, source_id, height)
    {
        Ok(recipe) => match insert_section_history(&recipe)? {
            Ok(result) => return Ok(result.to_string()),
            Err(e) => refusal = Some(e),
        },
        Err(e) => refusal = refusal.or(Some(e)),
    }
    let model =
        solidcraft_trivariate::solidcraft_polygon::extrude_source_sketch(input, source_id, height)
            .map_err(|e| {
                invalid(
                    "timeline",
                    format!("ring planner refused ({refusal:?}); legacy builder refused ({e})"),
                )
            })?;
    let inserted = insert_audited_model(&model)?;
    let mut result: Value =
        serde_json::from_str(&inserted).map_err(|e| invalid("timeline.add", e))?;
    result["planner"] = json!("legacy");
    result["ring_planner_refusal"] = json!(refusal);
    Ok(result.to_string())
}

fn insert_audited_model(model: &solidcraft_trivariate::json::Json) -> Result<String, PluginError> {
    audit_model(model)?;
    let step = solidcraft_trivariate::step_boundary::export_step(model)
        .map_err(|e| invalid("model", e))?;
    let step = ribbon::embed_model_in_step(&step, model)?;
    files::write_file(GRANT, "result.step", step.as_bytes())?;
    let inserted = insert_step_content_with_model(&step, model)?;
    Ok(inserted)
}

fn audit_model(model: &solidcraft_trivariate::json::Json) -> Result<(), PluginError> {
    let audit =
        solidcraft_trivariate::interchange::audit(model).map_err(|e| invalid("model", e))?;
    if audit
        .field("status")
        .and_then(solidcraft_trivariate::json::Json::text)
        != Ok("valid")
    {
        return Err(invalid(
            "model",
            "native trivariate audit did not return valid",
        ));
    }
    Ok(())
}

fn validate_construction_wire(feature: &serde_json::Map<String, Value>) -> Result<(), PluginError> {
    if feature.get("plane").is_none() {
        return Err(invalid(
            "descriptor",
            "preview sketch must declare its plane",
        ));
    }
    let curves = feature
        .get("sketch")
        .and_then(|sketch| sketch.get("curves"))
        .and_then(Value::as_array)
        .ok_or_else(|| invalid("descriptor", "preview sketch must contain sketch.curves"))?;
    if curves.is_empty()
        || curves.iter().any(|curve| {
            curve.get("type").and_then(Value::as_str) != Some("line")
                || curve.get("construction").and_then(Value::as_bool) != Some(true)
        })
    {
        return Err(invalid(
            "descriptor",
            "preview geometry must contain only construction lines",
        ));
    }
    Ok(())
}

fn strip_installed_feature(script: &mut Value, id: u64) {
    let Some(commands) = script.get_mut("commands").and_then(Value::as_array_mut) else {
        return;
    };
    commands.retain(|step| {
        let is_preview = step.get("command").and_then(Value::as_str) == Some("timeline.add")
            && step.pointer("/params/feature/id").and_then(Value::as_u64) == Some(id);
        !is_preview
    });
}

fn script_has_feature(script: &Value, id: u64, expected: &Value) -> bool {
    script
        .get("commands")
        .and_then(Value::as_array)
        .is_some_and(|steps| {
            steps.iter().any(|step| {
                step.get("command").and_then(Value::as_str) == Some("timeline.add")
                    && step.pointer("/params/feature/id").and_then(Value::as_u64) == Some(id)
                    && step.pointer("/params/feature") == Some(expected)
            })
        })
}

fn validate_leaf_name(path: &str) -> Result<(), PluginError> {
    let valid = !path.is_empty()
        && path.len() <= 128
        && path != "."
        && path != ".."
        && !path.starts_with('.')
        && path
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'));
    if valid {
        Ok(())
    } else {
        Err(invalid(
            "descriptor",
            "use a simple filename without folders or path traversal",
        ))
    }
}

fn invalid(field: &str, reason: impl ToString) -> PluginError {
    PluginError::InvalidInput(FieldFailure {
        field: field.into(),
        reason: reason.to_string(),
    })
}

export!(Plugin);

#[cfg(test)]
mod timeline_export_tests {
    use super::*;

    #[test]
    fn view_state_omission_does_not_block_design_snapshot() {
        let export = json!({
            "script": {"commands": []},
            "omitted": ["the Home view"]
        });
        assert!(validate_timeline_export(&export).is_ok());
    }

    #[test]
    fn unknown_omitted_design_content_still_refuses_snapshot() {
        let export = json!({
            "script": {"commands": []},
            "omitted": ["a sketch feature"]
        });
        let error = validate_timeline_export(&export).unwrap_err();
        assert!(error.to_string().contains("omitted design content"));
        assert!(error.to_string().contains("a sketch feature"));
    }

    #[test]
    fn malformed_omission_report_refuses_snapshot() {
        let export = json!({"script": {"commands": []}, "omitted": "the Home view"});
        assert!(validate_timeline_export(&export).is_err());
    }
}

#[cfg(test)]
#[path = "../tests/supports/bevel.rs"]
mod bevel_export_tests;

#[cfg(test)]
#[path = "../tests/supports/contacts.rs"]
mod contact_export_tests;

#[cfg(test)]
#[path = "../tests/supports/height.rs"]
mod height_tests;
