//! Only this boundary may call the SolidCraft command interface.
use super::{PluginError, Value, invalid, ribbon};
use solidcraft_trivariate::{edge_treatment_complex, embedded_edge_edit, fieldcraft_rims};

const COMMANDS: &[&str] = &[
    "plugin.preview",
    "view.fit",
    "parameters.list",
    "parameters.add",
    "timeline.export_script",
    "timeline.add",
    "browser.visibility",
    "view.visual_style",
    "select.clear",
    "timeline.edit",
    "timeline.suppress",
    "model.body_features",
    "model.faces",
    "solid.remove",
    "inspect.measure",
    "model.edges",
    "inspect.classify_points",
];

fn data(step: &str) -> Option<&str> {
    step.split_once("\nDATA;\n").map(|(_, entities)| entities)
}

// A single edit exports its replayed native model both for display and for
// the publication guard. Key reuse on the complete untrusted payload. The producer must
// replay the operand or supply the kernel’s sealed result for this transaction.
type VerifiedProjection = (solidcraft_trivariate::json::Json, String);
thread_local! {
    static LAST_PROJECTION: std::cell::RefCell<Option<VerifiedProjection>> =
        const { std::cell::RefCell::new(None) };
}

pub(super) fn verified_embedded_step(
    model: &solidcraft_trivariate::json::Json,
) -> Result<String, PluginError> {
    if let Some(step) = LAST_PROJECTION.with_borrow(|entry| {
        entry
            .as_ref()
            .filter(|(source, _)| source == model)
            .map(|(_, step)| step.clone())
    }) {
        return Ok(step);
    }
    let step = embedded_edge_edit::HostProjection::from_operand(model)
        .and_then(|projection| projection.export_step())
        .map_err(|e| invalid("native operand", e.details.explanation))?;
    LAST_PROJECTION.with_borrow_mut(|entry| *entry = Some((model.clone(), step.clone())));
    Ok(step)
}

/// Keep the publication guard bound to the exact model and projection returned
/// together by the kernel. Callers cannot populate this cache from arbitrary STEP.
pub(super) fn verified_transaction_step(
    result: embedded_edge_edit::AuthenticatedEdgeResult,
) -> Result<VerifiedProjection, PluginError> {
    let (model, _, projection) = result.into_parts();
    let step = projection
        .export_step()
        .map_err(|e| invalid("native operand", e.details.explanation))?;
    LAST_PROJECTION.with_borrow_mut(|entry| *entry = Some((model.clone(), step.clone())));
    Ok((model, step))
}

pub(super) fn verify_solid(step: &str) -> Result<(), PluginError> {
    let model = ribbon::step_embedded_model(step)?.ok_or_else(|| {
        invalid(
            "native operand",
            "solid publication requires an embedded trivariate volume",
        )
    })?;
    let actual =
        data(step).ok_or_else(|| invalid("native operand", "missing STEP DATA section"))?;
    let matches = |s: &str| data(s) == Some(actual);
    let valid = if model.field("schema").and_then(|s| s.text())
        == Ok(solidcraft_trivariate::nurbs_body::codec::SCHEMA)
    {
        let body = solidcraft_trivariate::nurbs_body::NurbsBody::from_json(&model)
            .map_err(|e| invalid("native operand", e))?;
        body.validate_interface_orientation()
            .map_err(|e| invalid("native operand", e))?;
        matches(
            &body
                .export_step_split_edges()
                .map_err(|e| invalid("native operand", e))?,
        )
    } else if embedded_edge_edit::is_operand(&model) {
        let expected = verified_embedded_step(&model)?;
        matches(&expected)
    } else if solidcraft_trivariate::section_patches::is_reference(&model) {
        // Native feature: the state of its verified sidecar revision.
        matches(&ribbon::referenced_step(&model)?)
    } else if model.field("schema").and_then(|s| s.text()) == Ok("fieldcraft_bore_rim_spans_v1") {
        matches(
            &fieldcraft_rims::export_stored_step(&model)
                .map_err(|e| invalid("native operand", e))?,
        )
    } else {
        let exchange = edge_treatment_complex::export_audited_operand_step(&model)
            .map_err(|e| invalid("native operand", e))?;
        matches(&exchange)
            || matches(
                &edge_treatment_complex::export_host_operand_step(&model)
                    .map_err(|e| invalid("native operand", e))?,
            )
    };
    if !valid {
        return Err(invalid(
            "native operand",
            "stored trivariate geometry does not reproduce the displayed STEP boundary",
        ));
    }
    Ok(())
}

fn authorize(name: &str, args: &str) -> Result<(), PluginError> {
    if !COMMANDS.contains(&name) {
        return Err(invalid(
            "command",
            format!("unapproved host command: {name}"),
        ));
    }
    if !matches!(name, "timeline.add" | "timeline.edit") {
        return Ok(());
    }
    let params: Value = serde_json::from_str(args).map_err(|e| invalid("command", e))?;
    let deny = || {
        invalid(
            "command",
            "only construction sketches and verified trivariate imports may be published",
        )
    };
    let keys = |value: &Value, allowed: &[&str]| {
        value
            .as_object()
            .is_some_and(|o| o.keys().all(|k| allowed.contains(&k.as_str())))
    };
    let step = if name == "timeline.edit" {
        if !keys(&params, &["feature", "set"]) || !keys(&params["set"], &["step"]) {
            return Err(deny());
        }
        &params["set"]["step"]
    } else {
        if !keys(&params, &["feature"]) {
            return Err(deny());
        }
        let feature = &params["feature"];
        if feature["type"] == "sketch" {
            return super::validate_construction_wire(feature.as_object().ok_or_else(deny)?);
        }
        if feature["type"] != "import"
            || !keys(
                feature,
                &["type", "step", "file", "name", "id", "suppressed"],
            )
        {
            return Err(deny());
        }
        &feature["step"]
    };
    verify_solid(step.as_str().ok_or_else(deny)?)
}

pub(super) fn run(name: &str, args: &str) -> Result<String, PluginError> {
    if SCRATCH.contains(&name) {
        let mode: Value = serde_json::from_str(&run("plugin.preview", "{}")?)
            .map_err(|e| invalid("preview", e))?;
        if mode["preview"] != true {
            return Err(invalid("preview", "Scratch design required"));
        }
    } else {
        authorize(name, args)?;
    }
    crate::craft::plugin::commands::run(name, args)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use std::collections::BTreeSet;

    #[test]
    fn manifest_grants_exactly_the_reviewed_commands() {
        let manifest: Value = serde_json::from_str(include_str!("../plugin.json")).unwrap();
        let grants = manifest["runtime"]["commands"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s.as_str().unwrap())
            .collect::<BTreeSet<_>>();
        assert_eq!(grants, COMMANDS.iter().copied().chain(SCRATCH).collect());
        assert_eq!(
            manifest["runtime"]["permissions"]["command_groups"],
            json!(["file"])
        );
    }

    #[test]
    fn native_only_policy_blocks_host_operations_and_disguised_imports() {
        for kind in [
            "fillet",
            "chamfer",
            "combine",
            "extrude",
            "box",
            "future_constructor",
        ] {
            assert!(authorize(&format!("solid.{kind}"), "{}").is_err());
            assert!(
                authorize(
                    "timeline.add",
                    &json!({"feature":{"type":kind}}).to_string()
                )
                .is_err()
            );
            assert!(
                authorize(
                    "timeline.edit",
                    &json!({"feature":1,"set":{"type":kind}}).to_string()
                )
                .is_err()
            );
        }
        for f in [
            json!({"type":"import","step":"plain STEP"}),
            json!({"type":"import","step":"","records":{}}),
        ] {
            assert!(authorize("timeline.add", &json!({"feature":f}).to_string()).is_err());
        }
    }

    #[test]
    fn native_operand_must_reproduce_the_actual_display_boundary() {
        let recipe =
            solidcraft_trivariate::json::parse(include_str!("../tests/companion/recipe.json"))
                .unwrap();
        let model = solidcraft_trivariate::interchange::build(&recipe).unwrap();
        let step = edge_treatment_complex::export_audited_operand_step(&model).unwrap();
        let marked = ribbon::embed_model_in_step(&step, &model).unwrap();
        assert!(verify_solid(&marked).is_ok());
        let changed = marked.replacen(
            "\nDATA;\n",
            "\nDATA;\n#999999 = CARTESIAN_POINT('',(0.,0.,0.));\n",
            1,
        );
        assert!(verify_solid(&changed).is_err());
    }
}

// Keep proxy operations outside the publication allowlist even when the
// manifest declares them. Recheck the host mode at the only call site.
const SCRATCH: [&str; 4] = [
    "solid.revolve",
    "solid.extrude",
    "solid.fillet",
    "solid.chamfer",
];
pub(super) fn scratch(entry: &str, params: &Value) -> Result<String, PluginError> {
    let name = format!("solid.{entry}");
    if !SCRATCH.contains(&name.as_str()) {
        return Err(invalid("preview", "Unknown preview command"));
    }
    let response = run(&name, &params.to_string())?;
    if matches!(entry, "revolve" | "extrude") {
        run("view.fit", "{}")?;
    }
    Ok(response)
}
