//! Edits of a sidecar revision (`native_feature_v1`) as JSON: typed
//! operations with an explicit `kind` discriminant (decision
//! `docs/decisions/2026-12-07-typed-native-operations.md`), and the local
//! read adaptation of S3 cap edits written without it.

use super::native_cap::NativeCapSelection;
use super::native_history::{
    BlindPocketRequest, EditEngine, NativeEdit, NativeOperation, PartitionChange,
    ThroughCutRequest, TransverseProfileRequest,
};
use super::through_cut::{CircularBlindPocket, PocketEntry, PocketFrame, ThroughCut};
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

fn q_vec_json(values: &[Q]) -> Json {
    Json::Array(values.iter().map(q_json).collect())
}

fn q_vec_from<const N: usize>(value: &Json) -> Result<[Q; N]> {
    let items = value.items()?;
    if items.len() != N {
        return Err("native_feature_invalid_pocket_vector");
    }
    let values = items.iter().map(q_from_json).collect::<Result<Vec<_>>>()?;
    values
        .try_into()
        .map_err(|_| "native_feature_invalid_pocket_vector")
}

fn optional_string(value: &Json) -> Result<Option<String>> {
    match value {
        Json::Null => Ok(None),
        Json::String(text) => Ok(Some(text.clone())),
        _ => Err("native_feature_invalid_optional_string"),
    }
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

fn frame_json(frame: &PocketFrame) -> Json {
    object([
        ("origin", q_vec_json(&frame.origin)),
        ("x_axis", q_vec_json(&frame.x_axis)),
        ("y_axis", q_vec_json(&frame.y_axis)),
        ("normal", q_vec_json(&frame.normal)),
    ])
}

fn read_frame(frame: &Json) -> Result<PocketFrame> {
    frame.keys(&["origin", "x_axis", "y_axis", "normal"])?;
    Ok(PocketFrame {
        origin: q_vec_from(frame.field("origin")?)?,
        x_axis: q_vec_from(frame.field("x_axis")?)?,
        y_axis: q_vec_from(frame.field("y_axis")?)?,
        normal: q_vec_from(frame.field("normal")?)?,
    })
}

fn transverse_json(r: &TransverseProfileRequest) -> Json {
    object([
        ("sketch_feature", Json::String(r.sketch_feature.clone())),
        ("host_entry_face", Json::String(r.host_entry_face.clone())),
        (
            "entry_face_identity",
            Json::String(r.entry_face_identity.clone()),
        ),
        ("profile", r.profile.clone()),
        ("frame", frame_json(&r.frame)),
        ("direction", Json::String("into_material".into())),
        ("depth", q_json(&r.depth)),
    ])
}
fn read_transverse(v: &Json) -> Result<TransverseProfileRequest> {
    v.keys(&[
        "sketch_feature",
        "host_entry_face",
        "entry_face_identity",
        "profile",
        "frame",
        "direction",
        "depth",
    ])?;
    if v.field("direction")?.text()? != "into_material" {
        return Err("invalid_transverse_profile_direction");
    }
    let profile = v.field("profile")?;
    let request = TransverseProfileRequest {
        contour: profile.field("id")?.text()?.to_owned(),
        profile: profile.clone(),
        depth: q_from_json(v.field("depth")?)?,
        frame: read_frame(v.field("frame")?)?,
        sketch_feature: v.field("sketch_feature")?.text()?.to_owned(),
        host_entry_face: v.field("host_entry_face")?.text()?.to_owned(),
        entry_face_identity: v.field("entry_face_identity")?.text()?.to_owned(),
    };
    request.validate()?;
    Ok(request)
}

fn blind_pocket_request_json(r: &BlindPocketRequest) -> Json {
    object([
        ("sketch_feature", Json::String(r.sketch_feature.clone())),
        (
            "entities",
            Json::Array(r.entities.iter().cloned().map(Json::String).collect()),
        ),
        (
            "source",
            object([
                ("host_entry_face", Json::String(r.host_entry_face.clone())),
                (
                    "entry_face_identity",
                    Json::String(r.entry_face_identity.clone()),
                ),
                (
                    "entry_region",
                    r.entry_region.clone().map_or(Json::Null, Json::String),
                ),
                (
                    "target_parent_hint",
                    r.target_parent_hint
                        .clone()
                        .map_or(Json::Null, Json::String),
                ),
            ]),
        ),
        (
            "profile",
            object([
                ("kind", Json::String("circle".into())),
                ("centre", q_vec_json(&r.pocket.centre)),
                ("radius", q_json(&r.pocket.radius)),
            ]),
        ),
        ("frame", frame_json(&r.frame)),
        ("direction", Json::String("into_material".into())),
        (
            "extent",
            object([
                ("kind", Json::String("blind".into())),
                ("depth", q_json(&r.pocket.depth)),
            ]),
        ),
        (
            "pocket",
            object([
                ("contour", Json::String(r.pocket.contour.clone())),
                ("operation_id", Json::String(r.pocket.operation_id.clone())),
                ("entity", Json::String(r.pocket.entity.clone())),
                (
                    "entry",
                    Json::String(
                        match r.pocket.entry {
                            PocketEntry::Upper => "end",
                            PocketEntry::Lower => "start",
                        }
                        .into(),
                    ),
                ),
            ]),
        ),
    ])
}

fn blind_pocket_request_from_json(v: &Json) -> Result<BlindPocketRequest> {
    v.keys(&[
        "sketch_feature",
        "entities",
        "source",
        "profile",
        "frame",
        "direction",
        "extent",
        "pocket",
    ])?;
    let source = v.field("source")?;
    source.keys(&[
        "host_entry_face",
        "entry_face_identity",
        "entry_region",
        "target_parent_hint",
    ])?;
    let profile = v.field("profile")?;
    profile.keys(&["kind", "centre", "radius"])?;
    if profile.field("kind")?.text()? != "circle" {
        return Err("native_feature_unknown_blind_pocket_profile");
    }
    let frame = v.field("frame")?;
    frame.keys(&["origin", "x_axis", "y_axis", "normal"])?;
    let extent = v.field("extent")?;
    extent.keys(&["kind", "depth"])?;
    if v.field("direction")?.text()? != "into_material" || extent.field("kind")?.text()? != "blind"
    {
        return Err("native_feature_unknown_blind_pocket_extent");
    }
    let pocket = v.field("pocket")?;
    pocket.keys(&["contour", "operation_id", "entity", "entry"])?;
    let entry = match pocket.field("entry")?.text()? {
        "end" => PocketEntry::Upper,
        "start" => PocketEntry::Lower,
        _ => return Err("native_feature_unknown_blind_pocket_entry"),
    };
    Ok(BlindPocketRequest {
        pocket: CircularBlindPocket {
            contour: pocket.field("contour")?.text()?.to_owned(),
            operation_id: pocket.field("operation_id")?.text()?.to_owned(),
            entity: pocket.field("entity")?.text()?.to_owned(),
            centre: q_vec_from(profile.field("centre")?)?,
            radius: q_from_json(profile.field("radius")?)?,
            depth: q_from_json(extent.field("depth")?)?,
            entry,
        },
        frame: read_frame(frame)?,
        sketch_feature: v.field("sketch_feature")?.text()?.to_owned(),
        entities: strings(v.field("entities")?)?,
        host_entry_face: source.field("host_entry_face")?.text()?.to_owned(),
        entry_face_identity: source.field("entry_face_identity")?.text()?.to_owned(),
        entry_region: optional_string(source.field("entry_region")?)?,
        target_parent_hint: optional_string(source.field("target_parent_hint")?)?,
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
        NativeOperation::PassageRound { key, operation } => vec![
            ("kind", Json::String("passage_round".into())),
            ("support", names(key)),
            ("operation", super::history::operation_json(*operation)),
        ],
        NativeOperation::StockJunction {
            selection,
            entities,
            operation,
            with_cap,
        } => vec![
            ("kind", Json::String("stock_junction".into())),
            ("wall_feature", Json::String(selection.wall_feature.clone())),
            ("cap", cap_side(selection.upper)),
            (
                "scope",
                Json::String(if *with_cap { "trihedral" } else { "vertical" }.into()),
            ),
            ("entities", names(entities)),
            ("operation", super::history::operation_json(*operation)),
        ],
        NativeOperation::CapTreatment {
            entities: _,
            selection,
            operation,
        } => vec![
            ("kind", Json::String("cap_treatment".into())),
            ("wall_feature", Json::String(selection.wall_feature.clone())),
            ("cap", cap_side(selection.upper)),
            ("operation", super::history::operation_json(*operation)),
        ],
        NativeOperation::TransverseProfile { request } => vec![
            ("kind", Json::String("transverse_profile_cut".into())),
            ("request", transverse_json(request)),
        ],
        NativeOperation::ThroughCut { request } => vec![
            ("kind", Json::String("through_cut".into())),
            ("request", cut_request_json(request)),
        ],
        NativeOperation::BlindPocket { request } => vec![
            ("kind", Json::String("blind_pocket".into())),
            ("request", blind_pocket_request_json(request)),
        ],
    };
    if let NativeOperation::CapTreatment { entities, .. } = &e.operation {
        if !entities.is_empty() {
            fields.push(("entities", names(entities)));
        }
    }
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
        Some("passage_round") => {
            v.keys(&[
                "kind",
                "support",
                "operation",
                "engine",
                "partition_change",
                "changed",
                "deleted",
            ])?;
            NativeOperation::PassageRound {
                key: strings(v.field("support")?)?
                    .try_into()
                    .map_err(|_| "passage_support")?,
                operation: super::history::operation_from_json(v.field("operation")?)?,
            }
        }
        Some("stock_junction") => {
            v.keys(&[
                "kind",
                "wall_feature",
                "cap",
                "scope",
                "entities",
                "operation",
                "engine",
                "partition_change",
                "changed",
                "deleted",
            ])?;
            let NativeOperation::CapTreatment {
                selection,
                operation,
                entities,
            } = cap_operation(v)?
            else {
                unreachable!()
            };
            if entities.len() != 2 {
                return Err("stock_corner_identity");
            }
            let with_cap = match v.field("scope")?.text()? {
                "trihedral" => true,
                "vertical" => false,
                _ => return Err("stock_corner_scope"),
            };
            NativeOperation::StockJunction {
                selection,
                operation,
                entities,
                with_cap,
            }
        }
        Some("cap_treatment") => {
            let mut keys = vec![
                "kind",
                "wall_feature",
                "cap",
                "operation",
                "engine",
                "partition_change",
                "changed",
                "deleted",
            ];
            if v.field("entities").is_ok() {
                keys.push("entities");
            }
            v.keys(&keys)?;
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
        Some("transverse_profile_cut") => {
            v.keys(&[
                "kind",
                "request",
                "engine",
                "partition_change",
                "changed",
                "deleted",
            ])?;
            NativeOperation::TransverseProfile {
                request: read_transverse(v.field("request")?)?,
            }
        }
        Some("blind_pocket") => {
            v.keys(&[
                "kind",
                "request",
                "engine",
                "partition_change",
                "changed",
                "deleted",
            ])?;
            NativeOperation::BlindPocket {
                request: blind_pocket_request_from_json(v.field("request")?)?,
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
    let entities = if let Ok(raw) = v.field("entities") {
        let ids = strings(raw)?;
        if ids.is_empty()
            || ids.iter().any(String::is_empty)
            || ids.windows(2).any(|p| p[0] >= p[1])
        {
            return Err("invalid_cap_entity_set");
        }
        ids
    } else {
        vec![]
    };
    Ok(NativeOperation::CapTreatment {
        entities,
        selection: NativeCapSelection {
            wall_feature: v.field("wall_feature")?.text()?.to_owned(),
            upper: cap_side_from(v.field("cap")?)?,
        },
        operation: super::history::operation_from_json(v.field("operation")?)?,
    })
}
