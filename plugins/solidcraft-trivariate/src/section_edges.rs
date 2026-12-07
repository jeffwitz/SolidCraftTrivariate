//! Edge treatments on native 2.5D features (bodies built by the ring
//! planner). The import STEP embeds only a reference
//! (`native_feature_ref_v1`: UUID, revision digest, host feature) to an
//! immutable sidecar revision in the companion directory
//! (`native-<uuid>-<digest>.json`, decision
//! `docs/decisions/2026-12-07-native-history-storage.md`). A cap treatment
//! is a native edit of the stored parents (`edit_cap` through
//! `NativeFeature`); a vertical-edge treatment changes the section (the base
//! is replanned and the native edits replayed). Host adapter only: no
//! geometric construction here.

use super::*;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::section_patches::{
    CornerTarget, EditEngine, FeatureReference, NativeFeature, REFERENCE_SCHEMA, ThroughCut,
    ThroughCutRequest, TreatmentStep, allocate_uuid, identity_json, identity_path, is_history,
    is_reference, reference_from_json, reference_json, revision_path, verified_revision,
};

pub(super) struct SectionImport {
    feature_id: u64,
    feature: NativeFeature,
    reference: FeatureReference,
}

/// Write the feature's current revision (immutable, content addressed;
/// read back and compared before it is referenced) and return the STEP of
/// its body with the reference embedded, and the revision digest.
fn publish(
    feature: &NativeFeature,
    host_feature: Option<u64>,
) -> Result<(String, String, solidcraft_trivariate::json::Json), PluginError> {
    let (text, revision) = feature.revision();
    let path = revision_path(feature.uuid(), &revision);
    crate::files::write_file(crate::GRANT, &path, text.as_bytes())?;
    let back = crate::files::read_file(crate::GRANT, &path)?;
    if back != text.as_bytes() {
        return Err(bad(
            "model",
            "the native sidecar revision did not read back identically",
        ));
    }
    let reference = reference_json(feature.uuid(), &revision, host_feature);
    let step = feature
        .body()
        .export_step_split_edges()
        .map_err(|e| bad("model", e))?;
    Ok((embed_model_in_step(&step, &reference)?, revision, reference))
}

/// A UUID derived from `seed` that no feature of the companion directory
/// has claimed; its claim is written and read back before use.
fn claim_uuid(seed: &str) -> Result<String, PluginError> {
    let uuid = allocate_uuid(seed.as_bytes(), |path| {
        crate::files::read_file(crate::GRANT, path).is_ok()
    });
    let path = identity_path(&uuid);
    let text = identity_json(&uuid);
    crate::files::write_file(crate::GRANT, &path, text.as_bytes())?;
    if crate::files::read_file(crate::GRANT, &path)? != text.as_bytes() {
        return Err(bad(
            "model",
            "the native feature identity claim did not read back identically",
        ));
    }
    Ok(uuid)
}

/// A new native feature for a section recipe: its first revision and the
/// STEP to insert (`Ok(Err(refusal))` when the ring planner refuses).
pub(crate) fn new_feature_step(
    recipe: &solidcraft_trivariate::json::Json,
) -> Result<Result<(String, solidcraft_trivariate::json::Json), &'static str>, PluginError> {
    // Identity: derived from the definition and the host timeline at
    // insertion, then made unique in the companion directory by its claim.
    let timeline = export_timeline()?;
    let seed = format!("{recipe}|{timeline}");
    let feature = match NativeFeature::new(claim_uuid(&seed)?, recipe.clone()) {
        Ok(feature) => feature,
        Err(refusal) => return Ok(Err(refusal)),
    };
    let (step, _, reference) = publish(&feature, None)?;
    Ok(Ok((step, reference)))
}

/// The feature referenced by an embedded model, read from its verified
/// sidecar revision.
fn load(
    model: &solidcraft_trivariate::json::Json,
) -> Result<(NativeFeature, FeatureReference), PluginError> {
    let reference = reference_from_json(model).map_err(|e| bad("model", e))?;
    let path = revision_path(&reference.uuid, &reference.revision);
    let bytes = crate::files::read_file(crate::GRANT, &path).map_err(|_| {
        bad(
            "model",
            format!("the native sidecar revision `{path}` is unavailable in the companion folder; the body is unchanged"),
        )
    })?;
    let text = std::str::from_utf8(&bytes).map_err(|e| bad("model", e))?;
    let feature = verified_revision(text, &reference).map_err(|e| bad("model", e))?;
    Ok((feature, reference))
}

/// The STEP a referenced native feature defines (operand checks).
pub(crate) fn referenced_step(
    model: &solidcraft_trivariate::json::Json,
) -> Result<String, PluginError> {
    let (feature, _) = load(model)?;
    feature
        .body()
        .export_step_split_edges()
        .map_err(|e| bad("model", e))
}

/// The selected body's import when it references a native feature whose
/// stored state reproduces the import's STEP data (operand check before
/// any edit).
pub(super) fn section_import(body: &str) -> Result<Option<SectionImport>, PluginError> {
    let raw = commands::run("model.body_features", "{}")?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    let Some(features) = data["bodies"]
        .as_array()
        .and_then(|rows| rows.iter().find(|row| row["body"] == body))
        .and_then(|row| row["features"].as_array())
    else {
        return Ok(None);
    };
    let timeline = export_timeline()?;
    let Ok((id, feature)) = sole_import(features, &timeline) else {
        return Ok(None);
    };
    let Some(step) = feature["step"].as_str() else {
        return Ok(None);
    };
    let Some(model) = step_embedded_model(step)? else {
        return Ok(None);
    };
    if is_history(&model) {
        return Err(bad(
            "model",
            "this import stores a section_history_v1 model (no longer supported): delete the import and extrude again",
        ));
    }
    if !is_reference(&model) {
        return Ok(None);
    }
    let (native, reference) = load(&model)?;
    let expected = native
        .body()
        .export_step_split_edges()
        .map_err(|e| bad("model", e))?;
    if step_data(step).is_none() || step_data(step) != step_data(&expected) {
        return Err(bad(
            "model",
            "the native sidecar revision does not reproduce the selected feature",
        ));
    }
    Ok(Some(SectionImport {
        feature_id: id,
        feature: native,
        reference,
    }))
}

/// Host face ordinal from a face name `F<feature>:face:<ordinal>` of this
/// import feature.
fn face_ordinal(name: &str, feature_id: u64) -> Result<usize, PluginError> {
    name.strip_prefix(&format!("F{feature_id}:face:"))
        .and_then(|n| n.parse().ok())
        .ok_or_else(|| {
            bad(
                "selection",
                format!("edge face `{name}` does not belong to the native import"),
            )
        })
}

fn operation(entry: &str, amount: f64) -> Result<EdgeOperation, PluginError> {
    let field = if entry == "fillet" {
        "radius_mm"
    } else {
        "distance_mm"
    };
    let size = quantized(amount).ok_or_else(|| {
        bad(
            field,
            "kernel edge treatment accepts at most six decimal places in millimetres",
        )
    })?;
    Ok(if entry == "fillet" {
        EdgeOperation::Fillet { radius_mm: size }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: size,
            setback_second_mm: size,
        }
    })
}

/// The amount as an exact multiple of the host quantum.
fn quantized(amount: f64) -> Option<RationalMeasure> {
    let scale = solidcraft_trivariate::tolerance::QUANTUM.denominator;
    let numerator = (amount * scale as f64).round();
    (numerator >= 1.0 && ((numerator / scale as f64) - amount).abs() <= 5e-10).then_some(
        RationalMeasure {
            numerator: numerator as i128,
            denominator: scale,
        },
    )
}

/// The edge is vertical and both its ends lie over the exact corner point
/// within the host match envelope.
fn verify_corner(edge: &EdgeRow, point: [f64; 2]) -> Result<(), PluginError> {
    let envelope =
        solidcraft_trivariate::tolerance::host_match(solidcraft_trivariate::tolerance::QUANTUM)
            .map_err(|e| bad("selection", e))?;
    let envelope = envelope.numerator as f64 / envelope.denominator as f64;
    let ok = match (edge.start, edge.end) {
        (Some(a), Some(b)) => {
            let over = |p: [f64; 3]| (p[0] - point[0]).hypot(p[1] - point[1]) <= envelope;
            over(a) && over(b) && (a[2] - b[2]).abs() > envelope
        }
        _ => false,
    };
    if !ok {
        return Err(bad(
            "selection",
            "the selected edge is not the vertical edge of the resolved sketch corner",
        ));
    }
    Ok(())
}

pub(super) fn apply(
    import: SectionImport,
    body: &str,
    entry: &str,
    amount: f64,
    edge_items: &[Value],
) -> Result<String, PluginError> {
    let SectionImport {
        feature_id,
        mut feature,
        reference,
    } = import;
    if edge_items.is_empty() {
        return Err(bad("selection", "Select edges of the native body."));
    }
    // Identity (D-S3.3). A reference not yet bound to a host feature (the
    // feature is inserted after its first revision) is bound on its first
    // edit under a newly claimed UUID, so a feature pasted or a document
    // copied before any edit gets its own identity; a reference bound to
    // another host feature (duplicated feature) is never edited in place.
    let identity = match reference.host_feature {
        Some(h) if h == feature_id => "kept",
        Some(_) => "duplicated",
        None => "bound",
    };
    if identity != "kept" {
        let seed = format!("{}|{feature_id}", reference.uuid);
        feature = feature.duplicate(claim_uuid(&seed)?);
    }
    let edges = edges(body)?;
    let resolver = feature.pick_resolver().map_err(|e| bad("model", e))?;
    // Every selected edge as (host row, two host face ordinals).
    let picked = edge_items
        .iter()
        .map(|item| {
            let index = item
                .get("index")
                .and_then(Value::as_u64)
                .ok_or_else(|| bad("selection", "a selected edge has no host index"))?;
            let edge = find_edge(&edges, index)?;
            let name = edge
                .name
                .as_deref()
                .ok_or_else(|| bad("selection", "a selected edge has no host name"))?;
            let sides = edge_face_sides(name);
            let [a, b] = sides.as_slice() else {
                return Err(bad("selection", "a selected edge must join two faces"));
            };
            Ok((
                edge,
                [face_ordinal(a, feature_id)?, face_ordinal(b, feature_id)?],
            ))
        })
        .collect::<Result<Vec<_>, PluginError>>()?;
    let operation = operation(entry, amount)?;
    let parents_before = feature.body().parents.clone();
    let refused = |e: &str| {
        bad(
            "selection",
            format!("the trivariate kernel refused the {entry} ({e}); the body is unchanged"),
        )
    };
    let vertical = match picked.as_slice() {
        [(edge, faces)] => resolver.resolve(*faces).ok().map(|pick| (edge, pick)),
        _ => None,
    };
    let mut report = match vertical {
        Some((edge, pick)) => {
            verify_corner(edge, pick.point_mm)?;
            let (treatment, result) = match pick.target {
                CornerTarget::Corner {
                    contour,
                    first,
                    second,
                } => (
                    "added",
                    feature.push_step(TreatmentStep {
                        contour,
                        first,
                        second,
                        operation,
                    }),
                ),
                CornerTarget::Treatment(k) => ("replaced", feature.replace_step(k, operation)),
            };
            result.map_err(|e| refused(e))?;
            // A section change: the base is replanned, the native edits are
            // replayed on it natively.
            json!({
                "treatment": treatment,
                "edit_engine": "section_rebuild",
                "partition_change": "section_changed",
                "fallback_reason": null,
                "native_edits_replayed": feature.edits().len(),
            })
        }
        None => {
            let (contour, upper) = cap_target(&feature, &resolver, &picked)?;
            let r = feature
                .cap_edit(&contour, upper, operation)
                .map_err(|e| refused(e))?;
            let (engine, partition, reason) = match &r.edit.engine {
                EditEngine::NativeParentEdit => ("native_parent_edit", "unchanged", None),
                EditEngine::NativeTopologyEdit => {
                    ("native_topology_edit", "local_replacement", None)
                }
                EditEngine::SectionRebuild {
                    on_base_plan,
                    reason,
                    ..
                } => (
                    "section_rebuild",
                    if *on_base_plan {
                        "unchanged"
                    } else {
                        "repartitioned"
                    },
                    Some(reason.clone()),
                ),
            };
            json!({
                "treatment": r.treatment,
                "edit_engine": engine,
                "partition_change": partition,
                "fallback_reason": reason,
                "contour": contour,
                "cap": if upper { "end" } else { "start" },
            })
        }
    };
    let (step, revision, _) = publish(&feature, Some(feature_id))?;
    commands::run(
        "timeline.edit",
        &json!({"feature":feature_id,"set":{"step":step}}).to_string(),
    )?;
    let selection_cleared = commands::run("select.clear", "{}").is_ok();
    let after = &feature.body().parents;
    let changed: Vec<&String> = after
        .iter()
        .filter(|p| !parents_before.contains(p))
        .map(|p| &p.id)
        .collect();
    let approximated = feature.body().boundary_regions.iter().find_map(|r| {
        r.metadata
            .field("offset_approximation")
            .ok()
            .map(|m| m.to_string())
    });
    report["changed_parents"] = json!(changed);
    report["parents"] = json!(after.len());
    report["unchanged_parents"] = json!(after.len() - changed.len());
    report["approximation"] = approximated
        .and_then(|m| serde_json::from_str::<Value>(&m).ok())
        .unwrap_or(Value::Null);
    report["native_edits"] = json!(feature.edits().len());
    report["section_steps"] = json!(feature.section().steps().len());
    report["uuid"] = json!(feature.uuid());
    report["revision"] = json!(revision);
    report["identity"] = json!(identity);
    report["feature_id"] = json!(feature_id);
    report["updated"] = json!(true);
    report["kernel"] = json!("trivariate");
    report["operation"] = json!(entry);
    report["selection_cleared"] = json!(selection_cleared);
    report["planner"] = json!("rings");
    report["body_status"] = json!("native");
    report["operand_schema"] = json!(REFERENCE_SCHEMA);
    Ok(report.to_string())
}

/// The one authored circle of a sketch: its curve id, centre (sketch
/// coordinates) and radius. Anything else is not a native through cut.
fn sketch_circle(sketch: &Value) -> Result<(String, [f64; 2], f64), PluginError> {
    let root = sketch.get("sketch").unwrap_or(sketch);
    let curves: Vec<&Value> = root["curves"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|c| c["construction"] != true && c.get("link").and_then(Value::as_str).is_none())
        .collect();
    let [circle] = curves.as_slice() else {
        return Err(bad(
            "contour",
            "a native through cut takes a sketch with exactly one circle",
        ));
    };
    if circle["type"] != "circle" {
        return Err(bad(
            "contour",
            "a native through cut takes a sketch with exactly one circle",
        ));
    }
    let id = circle["id"]
        .as_str()
        .filter(|s| !s.is_empty())
        .ok_or_else(|| bad("contour", "the circle has no stable sketch id"))?;
    let points = root["points"]
        .as_array()
        .ok_or_else(|| bad("contour", "sketch points are missing"))?;
    let centre = match &circle["c"] {
        Value::String(s) => points.iter().find(|p| p["id"] == s.as_str()),
        v => v.as_u64().and_then(|i| points.get(i as usize)),
    }
    .ok_or_else(|| bad("contour", "the circle centre is not a sketch point"))?;
    let pos = centre.get("pos").unwrap_or(centre);
    let xy = [pos[0].as_f64(), pos[1].as_f64()];
    let (Some(x), Some(y), Some(r)) = (xy[0], xy[1], circle["r"].as_f64()) else {
        return Err(bad("contour", "the circle has no numeric centre or radius"));
    };
    Ok((id.to_owned(), [x, y], r))
}

/// A host coordinate as an exact multiple of the quantum.
fn quantized_q(
    value: f64,
    field: &str,
) -> Result<solidcraft_trivariate::exact::bezier::Q, PluginError> {
    let scale = solidcraft_trivariate::tolerance::QUANTUM.denominator;
    let n = (value * scale as f64).round();
    if !n.is_finite() || (n / scale as f64 - value).abs() > 5e-10 {
        return Err(bad(
            field,
            "a native through cut accepts at most six decimal places in millimetres",
        ));
    }
    Ok(solidcraft_trivariate::exact::bezier::Q::new(
        (n as i64).into(),
        (scale as i64).into(),
    ))
}

/// A circular through cut drawn on a cap of a native feature (S4.2): the
/// circle and its plane are read from the sketch and the host frame, checked
/// against the native body (plane of one cap, through the whole height),
/// quantized, and cut by `NativeFeature::through_cut` (a native topology
/// edit: one untreated parent replaced locally). Returns the STEP of the new
/// revision (reference not yet bound to a host feature: the caller inserts
/// it as a new import) and the report; `None` when the body is not a native
/// feature. No host Boolean.
pub(crate) fn native_through_cut(
    body: &str,
    sketch: &Value,
    sketch_id: u64,
    frame: [[f64; 3]; 4],
    depth: f64,
) -> Result<Option<(String, Value)>, PluginError> {
    let Some(SectionImport {
        feature_id,
        mut feature,
        reference,
    }) = section_import(body)?
    else {
        return Ok(None);
    };
    let (curve, centre, radius) = sketch_circle(sketch)?;
    let envelope =
        solidcraft_trivariate::tolerance::host_match(solidcraft_trivariate::tolerance::QUANTUM)
            .map_err(|e| bad("plane", e))?;
    let envelope = envelope.numerator as f64 / envelope.denominator as f64;
    let [origin, x, y, normal] = frame;
    if (normal[2].abs() - 1.0).abs() > 1e-9 || normal[0].abs() > 1e-9 || normal[1].abs() > 1e-9 {
        return Err(bad(
            "plane",
            "a native through cut is drawn on a top or bottom face of the native body",
        ));
    }
    let height = feature.section().height_mm().map_err(|e| bad("model", e))?;
    let upper = if (origin[2] - height).abs() <= envelope {
        true
    } else if origin[2].abs() <= envelope {
        false
    } else {
        return Err(bad(
            "plane",
            "the sketch plane is not a top or bottom face of the native body",
        ));
    };
    if depth < height - envelope {
        return Err(bad(
            "height_mm",
            format!(
                "a native cut goes through the whole body ({height} mm); blind cuts are not supported yet"
            ),
        ));
    }
    let world = |k: usize| origin[k] + centre[0] * x[k] + centre[1] * y[k];
    let contour = format!("F{sketch_id}-{curve}");
    let request = ThroughCutRequest {
        cut: ThroughCut {
            contour: contour.clone(),
            operation_id: format!("{contour}-op"),
            entity: format!("F{sketch_id}:{curve}"),
            centre: [
                quantized_q(world(0), "contour")?,
                quantized_q(world(1), "contour")?,
            ],
            radius: quantized_q(radius, "contour")?,
        },
        sketch_feature: sketch_id.to_string(),
        entities: vec![curve],
        upper,
    };
    // Identity (D-S3.3): a reference bound to another host feature is never
    // edited in place.
    let identity = match reference.host_feature {
        Some(h) if h == feature_id => "kept",
        Some(_) => "duplicated",
        None => "bound",
    };
    if identity == "duplicated" {
        let seed = format!("{}|{feature_id}", reference.uuid);
        feature = feature.duplicate(claim_uuid(&seed)?);
    }
    let r = feature.through_cut(request).map_err(|e| {
        bad(
            "contour",
            format!("the trivariate kernel refused the through cut ({e}); the body is unchanged"),
        )
    })?;
    let (step, revision, _) = publish(&feature, None)?;
    let report = json!({
        "treatment": "added",
        "operation": "through_cut",
        "edit_engine": "native_topology_edit",
        "partition_change": r.edit.partition_change.name(),
        "fallback_reason": null,
        "contour": contour,
        "cap": if upper { "end" } else { "start" },
        "deleted_parents": r.edit.deleted,
        "created_parents": r.edit.changed,
        "parents": feature.body().parents.len(),
        "native_edits": feature.edits().len(),
        "uuid": feature.uuid(),
        "revision": revision,
        "identity": identity,
        "source_feature_id": feature_id,
        "kernel": "trivariate",
        "planner": "rings",
        "body_status": "native",
        "operand_schema": REFERENCE_SCHEMA,
    });
    Ok(Some((step, report)))
}

/// Horizontal edges of one cap contour: they must cover every sketch
/// entity of the contour (a whole-contour treatment) and lie in the cap
/// plane; returns the contour and the cap side.
fn cap_target(
    feature: &NativeFeature,
    resolver: &solidcraft_trivariate::section_patches::PickResolver,
    picked: &[(&EdgeRow, [usize; 2])],
) -> Result<(String, bool), PluginError> {
    let mut target: Option<(String, bool)> = None;
    let mut covered = std::collections::BTreeSet::new();
    for (edge, faces) in picked {
        let pick = resolver.resolve_cap(*faces).map_err(|e| {
            bad(
                "selection",
                format!("Select one vertical edge, or every edge of one contour of a top or bottom face ({e})."),
            )
        })?;
        match &target {
            None => target = Some((pick.contour.clone(), pick.upper)),
            Some((c, u)) if *c == pick.contour && *u == pick.upper => {}
            Some(_) => {
                return Err(bad(
                    "selection",
                    "The selected edges belong to several contours or caps: treat one contour at a time.",
                ));
            }
        }
        verify_cap_edge(
            edge,
            if pick.upper {
                feature.section().height_mm().map_err(|e| bad("model", e))?
            } else {
                0.0
            },
        )?;
        covered.insert(pick.entity);
    }
    let (contour, upper) = target.ok_or_else(|| bad("selection", "no edge selected"))?;
    let required = resolver.contour_entities(&contour);
    let missing = required.iter().filter(|e| !covered.contains(*e)).count();
    if missing > 0 {
        return Err(bad(
            "selection",
            format!(
                "Select every edge of this contour on the cap ({missing} of {} edges are missing); partial contours are not supported yet.",
                required.len()
            ),
        ));
    }
    Ok((contour, upper))
}

/// A cap edge is horizontal in the cap plane, within the host match
/// envelope.
fn verify_cap_edge(edge: &EdgeRow, z: f64) -> Result<(), PluginError> {
    let envelope =
        solidcraft_trivariate::tolerance::host_match(solidcraft_trivariate::tolerance::QUANTUM)
            .map_err(|e| bad("selection", e))?;
    let envelope = envelope.numerator as f64 / envelope.denominator as f64;
    let ok = [edge.start, edge.end]
        .iter()
        .all(|p| p.is_some_and(|p| (p[2] - z).abs() <= envelope));
    if !ok {
        return Err(bad(
            "selection",
            "a selected edge does not lie in the plane of the resolved cap",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edge(start: [f64; 3], end: [f64; 3]) -> EdgeRow {
        EdgeRow {
            index: 0,
            name: None,
            length: 0.0,
            start: Some(start),
            end: Some(end),
            mid: None,
        }
    }

    #[test]
    fn face_names_resolve_only_for_the_import_feature() {
        assert_eq!(face_ordinal("F3:face:12", 3).unwrap(), 12);
        assert!(face_ordinal("F4:face:12", 3).is_err());
        assert!(face_ordinal("F3:face:x", 3).is_err());
    }

    #[test]
    fn amounts_are_exact_multiples_of_the_quantum() {
        assert_eq!(
            quantized(0.5),
            Some(RationalMeasure {
                numerator: 500_000,
                denominator: 1_000_000
            })
        );
        assert_eq!(quantized(0.000_000_1), None);
        assert_eq!(quantized(1e-7 + 0.25), None);
    }

    #[test]
    fn only_the_vertical_edge_over_the_corner_is_accepted() {
        let corner = [40.0, 14.0];
        assert!(verify_corner(&edge([40.0, 14.0, 0.0], [40.0, 14.0, 6.0]), corner).is_ok());
        // Horizontal edge ending at the corner.
        assert!(verify_corner(&edge([40.0, 0.0, 0.0], [40.0, 14.0, 0.0]), corner).is_err());
        // Vertical edge elsewhere.
        assert!(verify_corner(&edge([40.0, 14.1, 0.0], [40.0, 14.1, 6.0]), corner).is_err());
        // Degenerate (a point).
        assert!(verify_corner(&edge([40.0, 14.0, 0.0], [40.0, 14.0, 0.0]), corner).is_err());
    }
}
