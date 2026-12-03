//! Append a through-cut of a treated stock to the existing native operand history.
use super::{cut_treated_rectangular_stock, recipe_json, FaceProfileExtrusion, FAMILY};
use crate::{
    edge_treatment_complex::{audited_operand_geometry, operand_history, with_operand_history},
    json::{object, Json},
};

/// Identify the provenance of a cap-only parent edit. This only selects the
/// cut adapter: its entry point still authenticates the complete geometry.
pub fn is_persistent_cap_stock(operand: &Json) -> bool {
    if !crate::embedded_edge_edit::is_operand(operand) {
        return false;
    }
    operand
        .field("operations")
        .and_then(Json::items)
        .is_ok_and(|records| !records.is_empty() && cap_prefix(records) == records.len())
}

/// A persistent rectangular edit begins with a complete cap and optionally
/// treats the opposite cap or one of its edges. The replay validates the
/// actual cap, walls and permissible range before using the view.
pub(crate) fn cap_prefix(records: &[Json]) -> usize {
    if !records.first().is_some_and(is_cap_record) {
        return 0;
    }
    1 + usize::from(records.get(1).is_some_and(|r| {
        is_cap_record(r)
            || (r.field("engine").and_then(Json::text) == Ok("treat_edges_v1")
                && r.field("selection_space").and_then(Json::text) == Ok("current")
                && r.field("selection")
                    .and_then(|s| s.field("kind"))
                    .and_then(Json::text)
                    == Ok("edge"))
    }))
}

pub(crate) fn is_cap_record(record: &Json) -> bool {
    record.field("engine").and_then(Json::text) == Ok("treat_edges_v1")
        && record.field("selection_space").and_then(Json::text) == Ok("current")
        && record
            .field("selection")
            .and_then(|s| s.field("kind"))
            .and_then(Json::text)
            == Ok("outer_cap_edges")
}

/// Materialize span views for the through-cut, keeping the persistent parent
/// and its exact edge operation as the authority for replay.
fn persistent_cap_cut_view(operand: &Json) -> Result<Json, &'static str> {
    let parent = crate::embedded_edge_edit::audit_operand(operand)
        .map_err(|_| "profile_cut_invalid_persistent_cap_history")?;
    parent
        .conforming_view()
        .map_err(|_| "profile_cut_invalid_persistent_cap_boundary")
}

/// Preserve the stock's native operation history and append the sketch parameters
/// needed to reproduce this subtraction on exactly the current geometry.
pub fn apply_treated_stock_cut(
    operand: &Json,
    profile: &FaceProfileExtrusion,
    operation_id: &str,
    span_entity_ids: &[String],
) -> Result<Json, &'static str> {
    let (current, root, mut operations) = if is_persistent_cap_stock(operand) {
        (
            persistent_cap_cut_view(operand)?,
            operand.field("source_model")?.clone(),
            operand.field("operations")?.items()?.to_vec(),
        )
    } else {
        let current = audited_operand_geometry(operand)?;
        let (root, records) =
            operand_history(operand)?.ok_or("through_cut_requires_treated_native_stock")?;
        (current, root, records)
    };
    let operation = object([
        ("engine", Json::String(FAMILY.into())),
        ("selection_space", Json::String("current".into())),
        ("operation_id", Json::String(operation_id.into())),
        ("profile", recipe_json(profile)),
        (
            "entity_ids",
            Json::Array(span_entity_ids.iter().cloned().map(Json::String).collect()),
        ),
    ]);
    let result = replay_cut(&current, &operation)?;
    operations.push(operation);
    let next = with_operand_history(result, root, operations)?;
    audited_operand_geometry(&next)?;
    Ok(next)
}

pub(crate) fn replay_cut(current: &Json, record: &Json) -> Result<Json, &'static str> {
    record.keys(&[
        "engine",
        "selection_space",
        "operation_id",
        "profile",
        "entity_ids",
    ])?;
    if record.field("engine")?.text()? != FAMILY
        || record.field("selection_space")?.text()? != "current"
    {
        return Err("invalid_through_cut_operation");
    }
    let id = record.field("operation_id")?.text()?;
    let profile = crate::face_profile_audit::parse_recipe(record.field("profile")?)?;
    if profile.operation != "cut" || recipe_json(&profile) != *record.field("profile")? {
        return Err("invalid_through_cut_profile");
    }
    let ids = record
        .field("entity_ids")?
        .items()?
        .iter()
        .map(|value| Ok(value.text()?.to_owned()))
        .collect::<Result<Vec<_>, &'static str>>()?;
    if ids.len() != profile.spans.len() || ids.is_empty() {
        return Err("face_profile_entity_count_mismatch");
    }
    cut_treated_rectangular_stock(current, &profile, id, &ids)
}
