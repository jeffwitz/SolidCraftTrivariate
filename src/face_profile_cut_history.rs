//! Append a through-cut of a treated stock to the existing native operand history.
use super::{cut_treated_rectangular_stock, recipe_json, FaceProfileExtrusion, FAMILY};
use crate::{
    edge_treatment_complex::{audited_operand_geometry, operand_history, with_operand_history},
    json::{object, Json},
};

/// Preserve the stock's native operation history and append the sketch parameters
/// needed to reproduce this subtraction on exactly the current geometry.
pub fn apply_treated_stock_cut(
    operand: &Json,
    profile: &FaceProfileExtrusion,
    operation_id: &str,
    span_entity_ids: &[String],
) -> Result<Json, &'static str> {
    let current = audited_operand_geometry(operand)?;
    let (root, mut operations) =
        operand_history(operand)?.ok_or("through_cut_requires_treated_native_stock")?;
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
