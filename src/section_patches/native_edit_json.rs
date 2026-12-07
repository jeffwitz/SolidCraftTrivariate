//! Edits of a sidecar revision (`native_feature_v1`) as JSON: typed
//! operations with an explicit `kind` discriminant (decision
//! `docs/decisions/2026-12-07-typed-native-operations.md`), and the local
//! read adaptation of S3 cap edits written without it.

use super::native_cap::NativeCapSelection;
use super::native_history::{
    EditEngine, NativeEdit, NativeOperation, PartitionChange, ThroughCutRequest,
};
use super::through_cut::ThroughCut;
use crate::exact::bezier::Q;
use crate::json::{object, Json};

type Result<T> = std::result::Result<T, &'static str>;

fn q_json(q: &Q) -> Json {
    object([
        ("numerator", Json::String(q.numer().to_string())),
        ("denominator", Json::String(q.denom().to_string())),
    ])
}

fn q_from_json(v: &Json) -> Result<Q> {
    v.keys(&["numerator", "denominator"])?;
    let int = |k: &str| -> Result<num_bigint::BigInt> {
        v.field(k)?
            .text()?
            .parse()
            .map_err(|_| "native_feature_invalid_rational")
    };
    let d = int("denominator")?;
    if d <= num_bigint::BigInt::from(0) {
        return Err("native_feature_invalid_rational");
    }
    Ok(Q::new(int("numerator")?, d))
}

fn strings(v: &Json) -> Result<Vec<String>> {
    v.items()?
        .iter()
        .map(|c| c.text().map(str::to_owned))
        .collect::<std::result::Result<Vec<_>, _>>()
}

fn cap_side(upper: bool) -> Json {
    Json::String(if upper { "end" } else { "start" }.into())
}

fn cap_side_from(v: &Json) -> Result<bool> {
    match v.text()? {
        "end" => Ok(true),
        "start" => Ok(false),
        _ => Err("native_feature_unknown_cap_side"),
    }
}

/// The persisted through cut request: exact quantized geometry, semantic
/// identity of the new hole, host dependencies, plane, direction, extent.
fn cut_request_json(r: &ThroughCutRequest) -> Json {
    object([
        ("sketch_feature", Json::String(r.sketch_feature.clone())),
        (
            "entities",
            Json::Array(r.entities.iter().cloned().map(Json::String).collect()),
        ),
        (
            "profile",
            object([
                ("kind", Json::String("circle".into())),
                (
                    "centre",
                    Json::Array(r.cut.centre.iter().map(q_json).collect()),
                ),
                ("radius", q_json(&r.cut.radius)),
            ]),
        ),
        (
            "plane",
            object([
                ("kind", Json::String("cap".into())),
                ("cap", cap_side(r.upper)),
            ]),
        ),
        ("direction", Json::String("into_material".into())),
        ("extent", Json::String("through_all".into())),
        (
            "hole",
            object([
                ("contour", Json::String(r.cut.contour.clone())),
                ("operation_id", Json::String(r.cut.operation_id.clone())),
                ("entity", Json::String(r.cut.entity.clone())),
            ]),
        ),
    ])
}

fn cut_request_from_json(v: &Json) -> Result<ThroughCutRequest> {
    v.keys(&[
        "sketch_feature",
        "entities",
        "profile",
        "plane",
        "direction",
        "extent",
        "hole",
    ])?;
    let profile = v.field("profile")?;
    profile.keys(&["kind", "centre", "radius"])?;
    if profile.field("kind")?.text()? != "circle" {
        return Err("native_feature_unknown_cut_profile");
    }
    let centre = profile.field("centre")?.items()?;
    let [x, y] = centre else {
        return Err("native_feature_invalid_cut_centre");
    };
    let plane = v.field("plane")?;
    plane.keys(&["kind", "cap"])?;
    if plane.field("kind")?.text()? != "cap"
        || v.field("direction")?.text()? != "into_material"
        || v.field("extent")?.text()? != "through_all"
    {
        return Err("native_feature_unknown_cut_extent");
    }
    let hole = v.field("hole")?;
    hole.keys(&["contour", "operation_id", "entity"])?;
    Ok(ThroughCutRequest {
        cut: ThroughCut {
            contour: hole.field("contour")?.text()?.to_owned(),
            operation_id: hole.field("operation_id")?.text()?.to_owned(),
            entity: hole.field("entity")?.text()?.to_owned(),
            centre: [q_from_json(x)?, q_from_json(y)?],
            radius: q_from_json(profile.field("radius")?)?,
        },
        sketch_feature: v.field("sketch_feature")?.text()?.to_owned(),
        entities: strings(v.field("entities")?)?,
        upper: cap_side_from(plane.field("cap")?)?,
    })
}

fn engine_json(engine: &EditEngine) -> Json {
    match engine {
        EditEngine::NativeParentEdit => {
            object([("kind", Json::String("native_parent_edit".into()))])
        }
        EditEngine::NativeTopologyEdit => {
            object([("kind", Json::String("native_topology_edit".into()))])
        }
        EditEngine::SectionRebuild {
            variant,
            on_base_plan,
            reason,
        } => object([
            ("kind", Json::String("section_rebuild".into())),
            ("plan_variant", Json::Number(variant.to_string())),
            ("on_base_plan", Json::Bool(*on_base_plan)),
            ("reason", Json::String(reason.clone())),
        ]),
    }
}

fn engine_from_json(engine: &Json) -> Result<EditEngine> {
    Ok(match engine.field("kind")?.text()? {
        "native_parent_edit" => {
            engine.keys(&["kind"])?;
            EditEngine::NativeParentEdit
        }
        "native_topology_edit" => {
            engine.keys(&["kind"])?;
            EditEngine::NativeTopologyEdit
        }
        "section_rebuild" => {
            engine.keys(&["kind", "plan_variant", "on_base_plan", "reason"])?;
            EditEngine::SectionRebuild {
                variant: engine.field("plan_variant")?.number()?,
                on_base_plan: matches!(engine.field("on_base_plan")?, Json::Bool(true)),
                reason: engine.field("reason")?.text()?.to_owned(),
            }
        }
        _ => return Err("native_feature_unknown_engine"),
    })
}

/// One edit of a revision: an explicit `kind` discriminant (additive
/// extension of `native_feature_v1`, decision
/// `2026-12-07-typed-native-operations.md`).
pub(super) fn edit_json(e: &NativeEdit) -> Json {
    let names = |v: &[String]| Json::Array(v.iter().cloned().map(Json::String).collect());
    let mut fields = match &e.operation {
        NativeOperation::CapTreatment {
            selection,
            operation,
        } => vec![
            ("kind", Json::String("cap_treatment".into())),
            ("wall_feature", Json::String(selection.wall_feature.clone())),
            ("cap", cap_side(selection.upper)),
            ("operation", super::history::operation_json(*operation)),
        ],
        NativeOperation::ThroughCut { request } => vec![
            ("kind", Json::String("through_cut".into())),
            ("request", cut_request_json(request)),
        ],
    };
    fields.extend([
        ("engine", engine_json(&e.engine)),
        (
            "partition_change",
            Json::String(e.partition_change.name().into()),
        ),
        ("changed", names(&e.changed)),
        ("deleted", names(&e.deleted)),
    ]);
    Json::Object(fields.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
}

/// Read one edit. An edit without `kind` is a cap treatment written before
/// the typed extension (S3 revisions; local read adaptation: no
/// `partition_change`, taken from the engine, and no `deleted`).
pub(super) fn edit_from_json(v: &Json) -> Result<NativeEdit> {
    let kind = match v.field("kind") {
        Ok(k) => Some(k.text()?),
        Err(_) => None,
    };
    let operation = match kind {
        None => {
            v.keys(&["wall_feature", "cap", "operation", "engine", "changed"])?;
            cap_operation(v)?
        }
        Some("cap_treatment") => {
            v.keys(&[
                "kind",
                "wall_feature",
                "cap",
                "operation",
                "engine",
                "partition_change",
                "changed",
                "deleted",
            ])?;
            cap_operation(v)?
        }
        Some("through_cut") => {
            v.keys(&[
                "kind",
                "request",
                "engine",
                "partition_change",
                "changed",
                "deleted",
            ])?;
            NativeOperation::ThroughCut {
                request: cut_request_from_json(v.field("request")?)?,
            }
        }
        Some(_) => return Err("native_feature_unknown_operation_kind"),
    };
    let engine = engine_from_json(v.field("engine")?)?;
    let partition_change = match kind {
        None => engine.default_partition_change(),
        Some(_) => PartitionChange::from_name(v.field("partition_change")?.text()?)?,
    };
    Ok(NativeEdit {
        operation,
        partition_change,
        engine,
        changed: strings(v.field("changed")?)?,
        deleted: match kind {
            None => Vec::new(),
            Some(_) => strings(v.field("deleted")?)?,
        },
    })
}

fn cap_operation(v: &Json) -> Result<NativeOperation> {
    Ok(NativeOperation::CapTreatment {
        selection: NativeCapSelection {
            wall_feature: v.field("wall_feature")?.text()?.to_owned(),
            upper: cap_side_from(v.field("cap")?)?,
        },
        operation: super::history::operation_from_json(v.field("operation")?)?,
    })
}
