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
#[path = "crossing.rs"]
mod crossing;
#[path = "design_tree.rs"]
mod design_tree;
#[path = "parameters.rs"]
mod parameters;
#[path = "simulation.rs"]
mod simulation;
pub(crate) use simulation::simulation_command;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::section_patches::{
    BlindPocketRequest, CircularBlindPocket, CornerTarget, EditEngine, FeatureReference,
    NativeFeature, PickResolver, PocketEntry, PocketFrame, REFERENCE_SCHEMA, ThroughCut,
    ThroughCutRequest, TreatmentStep, allocate_uuid, identity_json, identity_path, is_history,
    is_reference, reference_from_json, reference_json, revision_path, verified_revision,
};

pub(super) struct SectionImport {
    feature_id: u64,
    pub(super) feature: NativeFeature,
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
    let reference = reference_json(feature.uuid(), &revision, host_feature);
    let step = feature
        .body()
        .export_step_split_edges()
        .map_err(|e| bad("model", e))?;
    let presentation = embed_model_in_step(&step, &reference)?;
    let path = revision_path(feature.uuid(), &revision);
    crate::files::write_file(crate::GRANT, &path, text.as_bytes())?;
    let back = crate::files::read_file(crate::GRANT, &path)?;
    if back != text.as_bytes() {
        return Err(bad(
            "model",
            "the native sidecar revision did not read back identically",
        ));
    }
    if let Some(id) = host_feature {
        design_tree::refresh(feature, id, &revision);
    }
    Ok((presentation, revision, reference))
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
    let (step, revision, reference) = publish(&feature, None)?;
    design_tree::refresh(&feature, crate::next_feature_id(&timeline)?, &revision);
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
    let reference = reference_from_json(model).map_err(|e| bad("model", e))?;
    if let Some(step) = crossing::guard(&reference)? {
        return Ok(step);
    }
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
    Ok(checked_import(body, |f| {
        f.body().export_step_split_edges().map(|s| (s, ()))
    })?
    .map(|(import, ())| import))
}

pub(super) fn edge_import(
    body: &str,
) -> Result<Option<(SectionImport, PickResolver)>, PluginError> {
    checked_import(body, NativeFeature::step_and_pick_resolver)
}

fn checked_import<T>(
    body: &str,
    present: impl FnOnce(&NativeFeature) -> Result<(String, T), String>,
) -> Result<Option<(SectionImport, T)>, PluginError> {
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
    verified_import(id, feature, present)
}

fn verified_import<T>(
    id: u64,
    feature: &Value,
    present: impl FnOnce(&NativeFeature) -> Result<(String, T), String>,
) -> Result<Option<(SectionImport, T)>, PluginError> {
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
    let (expected, context) = present(&native).map_err(|e| bad("model", e))?;
    if step_data(step).is_none() || step_data(step) != step_data(&expected) {
        return Err(bad(
            "model",
            "the native sidecar revision does not reproduce the selected feature",
        ));
    }
    Ok(Some((
        SectionImport {
            feature_id: id,
            feature: native,
            reference,
        },
        context,
    )))
}

/// Authenticate that an explicitly selected current body is the native
/// descendant that already contains this sketch's blind pocket.
pub(crate) fn existing_blind_pocket_matches_sketch(
    body: &str,
    sketch: &Value,
    sketch_id: u64,
    host_entry_face: &str,
) -> Result<bool, PluginError> {
    let Some(import) = section_import(body)? else {
        return Ok(false);
    };
    if spline_cut::existing_transverse(&import.feature, sketch_id, host_entry_face).is_some() {
        return Ok(true);
    }
    if authored_circle(sketch).is_none() {
        return Ok(
            spline_cut::existing_entry(&import.feature, sketch_id, host_entry_face)?.is_some(),
        );
    }
    let (curve, _, _) = sketch_circle(sketch)?;
    let contour = format!("F{sketch_id}-{curve}");
    let Some(index) = import.feature.blind_pocket_index(&contour) else {
        return Ok(false);
    };
    let request = import.feature.edits()[index]
        .operation
        .blind_pocket()
        .ok_or_else(|| bad("model", "blind-pocket contour index is inconsistent"))?;
    Ok(request.host_entry_face == host_entry_face
        && request.sketch_feature == sketch_id.to_string()
        && request.pocket.entity == curve
        && request.entities.len() == 1
        && request.entities[0] == curve
        && request.entry_region.is_some()
        && request.target_parent_hint.is_some()
        && !request.entry_face_identity.is_empty())
}

/// Allow the legacy cut route only when a complete body inventory proves the
/// target is not native. Missing inventory is a refusal, never permission to
/// fall through to a host Boolean.
pub(crate) fn ensure_host_cut_fallback_allowed(body: &str) -> Result<(), PluginError> {
    let raw = commands::run("model.body_features", "{}")?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    ensure_host_cut_fallback_allowed_from_inventory(&data, body)
}

fn ensure_host_cut_fallback_allowed_from_inventory(
    data: &Value,
    body: &str,
) -> Result<(), PluginError> {
    let rows = data["bodies"].as_array().ok_or_else(|| {
        bad(
            "selection",
            "body inventory is incomplete; host cut fallback refused",
        )
    })?;
    let row = rows.iter().find(|row| row["body"] == body).ok_or_else(|| {
        bad(
            "target_body",
            "selected body is absent from the complete inventory; host cut fallback refused",
        )
    })?;
    let features = row["features"].as_array().ok_or_else(|| {
        bad(
            "selection",
            "body feature inventory is incomplete; host cut fallback refused",
        )
    })?;
    if has_native_section_import(features)? {
        return Err(bad(
            "target_body",
            "this body contains a native trivariate import but has no supported native cut route; no host Boolean was attempted",
        ));
    }
    Ok(())
}

fn has_native_section_import(features: &[Value]) -> Result<bool, PluginError> {
    for feature in features {
        let Some(step) = feature.get("step").and_then(Value::as_str) else {
            continue;
        };
        let Some(model) = step_embedded_model(step)? else {
            continue;
        };
        if is_history(&model) || is_reference(&model) {
            return Ok(true);
        }
    }
    Ok(false)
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
    (import, resolver): (SectionImport, PickResolver),
    body: &str,
    entry: &str,
    amount: f64,
    second: Option<f64>,
    edge_items: &[Value],
    whole_cap_contour: bool,
    tangent: bool,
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
            if item.get("name").and_then(Value::as_str).is_some_and(|saved| saved != name) {
                return Err(bad("selection", "Le nom de l’arête ne correspond plus à la sélection. Sélectionnez de nouveau le bord sur la pièce actuelle."));
            }
            let sides = edge_face_sides(name);
            let [a, b] = sides.as_slice() else {
                return Err(bad("selection", "a selected edge must join two faces"));
            };
            let faces = [face_ordinal(a, feature_id)?, face_ordinal(b, feature_id)?];
            if faces[0] == faces[1] || resolver.is_planar_partition_seam(feature.body(), faces) {
                return Err(bad("selection", "Cette couture appartient à la même face. Sélectionnez une arête entre deux faces de conception."));
            }
            Ok((
                edge,
                faces,
                item.get("point")
                    .filter(|p| !p.is_null())
                    .map(|p| vec3(p, "selection"))
                    .transpose()?,
            ))
        })
        .collect::<Result<Vec<_>, PluginError>>()?;
    let mut operation = operation(entry, amount)?;
    if let (
        EdgeOperation::Chamfer {
            setback_second_mm, ..
        },
        Some(other),
    ) = (&mut operation, second)
    {
        *setback_second_mm = quantized(other)
            .ok_or_else(|| bad("distance2_mm", "Seconde distance hors précision."))?;
    }
    let parents_before = feature.body().parents.clone();
    let refused = |e: &str| {
        bad(
            "selection",
            format!("the trivariate kernel refused the {entry} ({e}); the body is unchanged"),
        )
    };
    let vertical = match picked.as_slice() {
        [(edge, faces, _)] if !whole_cap_contour => {
            resolver.resolve(*faces).ok().map(|pick| (edge, pick))
        }
        _ => None,
    };
    let passage = match picked.as_slice() {
        [(edge, faces, _)] if !whole_cap_contour => match (edge.start, edge.end) {
            (Some(a), Some(b)) => resolver
                .passage_pick(feature.body(), *faces, [a, b])
                .map_err(|e| bad("selection", e))?,
            _ => None,
        },
        _ => None,
    };
    let local = if !whole_cap_contour && passage.is_none() {
        stock_corner_pick(&feature, &resolver, &picked, operation)?
    } else {
        None
    };
    let mut report = if let Some(key) = passage {
        let r = feature.passage_round(key, operation).map_err(|e| {
            bad(
                "selection",
                format!("Congé intérieur impossible sur ce segment ({e})."),
            )
        })?;
        json!({"treatment":r.treatment,"edit_engine":"native_topology_edit","partition_change":r.edit.partition_change.name(),"fallback_reason":null})
    } else if let Some(CornerAction::Section { step, upper, rails }) = local {
        let contour = step.contour.clone();
        let r = feature
            .incident_edges(step, upper, rails)
            .map_err(|e| refused(e))?;
        json!({"treatment":r.treatment,"edit_engine":"section_rebuild",
               "partition_change":"section_changed","fallback_reason":null,
               "contour":contour,"corner":true})
    } else if let Some(CornerAction::Stock(contour, entities, cap)) = local {
        let r = feature.stock_junction(&contour, entities, cap, operation).map_err(|e| {
            bad("selection", format!("Le raccord de cet angle nécessite deux bandes latérales droites et assez de matière. La pièce est inchangée ({e})."))
        })?;
        json!({"treatment":r.treatment,"edit_engine":"native_parent_edit",
               "partition_change":r.edit.partition_change.name(),"fallback_reason":null,
               "contour":contour,"corner":true})
    } else {
        match vertical {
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
                let CapTarget {
                    entities,
                    contour,
                    upper,
                    floor,
                } = cap_target(&feature, &resolver, &picked, whole_cap_contour, tangent)?;
                if floor && entry != "chamfer" {
                    return Err(bad(
                        "selection",
                        "Le congé du bord de fond de poche n’est pas pris en charge.",
                    ));
                }
                let r = feature.continue_cap(&contour, upper, operation,entities).map_err(|e| {
                if e=="transverse_opening_requires_new_cut" {
                    return bad("selection","Cette coupe utilise une ancienne interpolation. Recréez la coupe latérale depuis son esquisse pour activer le raccord tangent.")
                } else if e=="turn_clearance" {
                    return bad("selection","La bande de raccordement atteindrait la coupe voisine. Réduisez la taille du traitement.")
                } else if floor {
                    let message = match e {
                        "blind_floor_chamfer_radial_clearance" => "La distance du chanfrein doit être strictement inférieure au rayon du fond de poche.",
                        "blind_floor_chamfer_wall_clearance" => "La distance du chanfrein doit être strictement inférieure à la hauteur de paroi disponible entre le fond et le traitement de l’ouverture.",
                        "blind_floor_chamfer_requires_compact_disk" => "Le chanfrein de fond requiert une poche circulaire à remplissage compact.",
                        "blind_floor_chamfer_cell_folds" => "Cette distance entraînerait un repli du volume. Réduisez la distance du chanfrein.",
                        "blind_floor_chamfer_cell_inconclusive" => "Le noyau ne peut pas certifier cette géométrie de chanfrein.",
                        _ => "Le noyau a refusé la construction du chanfrein de fond.",
                    };
                    return bad("selection", format!("{message} ({e})"));
                }

                let explanation = match e {
                    "partial_cap_distinct_fillet_profiles" => Some("Le raccord de deux congés de rayons différents sur ce contour ne peut pas être certifié. Utilisez le même rayon."),
                    "partial_cap_chamfer_inside_fillet" => Some("Le chanfrein doit atteindre au moins la hauteur du congé voisin pour garantir leur raccord."),
                    "partial_cap_after_whole_contour" => Some("Ce contour a déjà été traité en entier. Modifiez le traitement initial ou annulez-le avant de sélectionner un côté."),
                    "partial_cap_requires_stock" => Some("Sélectionnez un bord extérieur ou celui d’un perçage traversant."),
                    "partial_cap_tangent_stop" => Some("Cette arête se prolonge sans angle. Activez « Chaîne tangente » ou sélectionnez aussi le prolongement."),
                    "partial_cap_curve_requires_radial_end" => Some("Le traitement doit se terminer à angle droit contre une paroi plane. Vérifiez les deux extrémités."),
                    "partial_cap_graph_offset_unproven" => Some("Le décalage sur cette courbe dépasse le budget de précision. Réduisez la taille du traitement."),
                    "partial_cap_curve_corner" => Some("Le raccord de deux arêtes dont une courbe exige une tangence au sommet commun."),
                    "partial_cap_requires_linear_outline" => Some("L’arête sélectionnée et les côtés qui la terminent doivent être rectilignes."),
                    "partial_cap_requires_orthogonal_ends" => Some("Cette jonction de sommet exige des angles droits aux extrémités."),
                    "partial_cap_parallel_transition" => Some("Sélectionnez aussi le prolongement rectiligne de cette arête."),
                    "partial_cap_endpoint_collision" => Some("Le traitement atteint une extrémité voisine. Réduisez sa taille."),
                    "partial_cap_direction_unproven" => Some("Le noyau ne peut pas garantir la précision du raccord oblique."),
                    "partial_cap_bounded_mixed_profiles" => Some("Sur ce contour oblique, utilisez un seul type et une seule taille de traitement."),
                    _ => None,
                };
                if let Some(message) = explanation {
                    return bad("selection",message);
                }
                if e == "native_cap_no_plain_span" {
                    return bad("selection", "Le noyau a reconnu le contour mais ne trouve aucune portée d’extrusion droite pour y construire le traitement (native_cap_no_plain_span).");
                }
                if matches!(e, "native_cap_treatment_exceeds_layer" | "native_cap_blind_floor_clearance") {
                    let limit = feature.section().recipe().ok().and_then(|recipe| {
                        let ops = recipe.field("operations").ok()?.items().ok()?;
                        let cut = ops.iter().find(|op| op.field("id").and_then(|id| id.text()) == Ok(&contour))?;
                        let interval = cut.field("z_interval_mm").ok()?.items().ok()?;
                        let [a, b] = interval else { return None };
                        let d = b.to_string().parse::<f64>().ok()? - a.to_string().parse::<f64>().ok()?;
                        (d.is_finite() && d > 0.0).then_some(d)
                    });
                    let parameter = if entry == "fillet" { "rayon" } else { "distance" };
                    let ceiling = limit.map(|d| format!(" La profondeur axiale de ce profil est de {d} mm.")).unwrap_or_default();
                    bad("selection", format!("Le {parameter} demandé dépasse la place disponible sur le bord sélectionné.{ceiling} Saisissez un {parameter} strictement inférieur à la hauteur de la couche, puis validez à nouveau."))
                } else {
                    refused(e)
                }
            })?;
                let (engine, reason) = engine_report(&r.edit.engine);
                let partition = r.edit.partition_change.name();
                json!({
                    "treatment": r.treatment,
                    "edit_engine": engine,
                    "partition_change": partition,
                    "fallback_reason": reason,
                    "contour": contour,
                    "cap": if floor { "pocket_floor" } else if upper { "end" } else { "start" },
                })
            }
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
    let circle = authored_circle(sketch)
        .ok_or_else(|| bad("contour", "expected a single authored circle"))?;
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
            "a native circular cut accepts at most six decimal places in millimetres",
        ));
    }
    Ok(solidcraft_trivariate::exact::bezier::Q::new(
        (n as i64).into(),
        (scale as i64).into(),
    ))
}

struct NativeCutInput {
    curve: String,
    centre: [solidcraft_trivariate::exact::bezier::Q; 2],
    radius: solidcraft_trivariate::exact::bezier::Q,
    depth: solidcraft_trivariate::exact::bezier::Q,
    body_height: solidcraft_trivariate::exact::bezier::Q,
    height_mm: f64,
    entry_origin_z: f64,
    upper: bool,
}

/// Plane components use the same host-to-rational conversion as the persisted frame.
fn lateral_sketch(frame: &[[f64; 3]; 4]) -> bool {
    quantized_q(frame[3][2], "plane")
        .is_ok_and(|z| z == solidcraft_trivariate::exact::bezier::Q::from_integer(0.into()))
}

/// Preserve the specialized circular construction only for a single authored
/// circle. All other profiles go through the contour planner, which checks
/// closure and certifies the cut. Linked face edges are sketch references.
fn authored_circle(sketch: &Value) -> Option<&Value> {
    let root = sketch.get("sketch").unwrap_or(sketch);
    let mut curves = root["curves"]
        .as_array()?
        .iter()
        .filter(|c| c["construction"] != true && c.get("link").and_then(Value::as_str).is_none());
    let first = curves.next()?;
    (first["type"] == "circle" && curves.next().is_none()).then_some(first)
}

#[path = "section_spline_cut.rs"]
mod spline_cut;

/// Route a circular cut to the native trivariate kernel, never to a host
/// Boolean. The plugin translates the exact request and publishes the kernel
/// result; construction and support validation remain in the library.
pub(crate) fn native_through_cut(
    body: &str,
    sketch: &Value,
    sketch_id: u64,
    frame: [[f64; 3]; 4],
    depth: f64,
    through_all: bool,
    host_entry_face: Option<String>,
    host_face_name: Option<String>,
) -> Result<Option<(String, Value)>, PluginError> {
    let Some(SectionImport {
        feature_id,
        mut feature,
        reference,
    }) = section_import(body)?
    else {
        return Ok(None);
    };
    let depth = if through_all {
        if lateral_sketch(&frame) {
            return Err(bad(
                "through_all",
                "Pour une coupe latérale, indiquez une profondeur.",
            ));
        }
        feature.section().height_mm().map_err(|e| bad("model", e))?
    } else {
        depth
    };
    if authored_circle(sketch).is_none() || lateral_sketch(&frame) {
        return spline_cut::apply(
            feature,
            &reference,
            feature_id,
            sketch,
            sketch_id,
            frame,
            depth,
            host_face_name.as_deref(),
            host_entry_face.as_deref(),
        )
        .map(Some);
    }
    let input = native_cut_input(&feature, sketch, frame, depth)?;
    let contour = format!("F{sketch_id}-{}", input.curve);
    let operation_id = format!("{contour}-op");
    let identity = bind_feature_identity(&mut feature, &reference, feature_id)?;
    let existing = feature.blind_pocket_index(&contour);
    if is_blind_pocket_depth(&input.depth, &input.body_height) {
        let (request, replacing, entry_face_identity) = prepare_blind_pocket_request(
            &feature,
            &input,
            sketch_id,
            &contour,
            operation_id,
            host_entry_face,
            host_face_name,
            existing,
            feature_id,
        )?;
        return apply_blind_pocket(
            &mut feature,
            request,
            replacing,
            &contour,
            input.upper,
            identity,
            entry_face_identity,
            feature_id,
        )
        .map(Some);
    }
    if existing.is_some() {
        return Err(bad(
            "height_mm",
            "changing a native blind pocket into a through cut is not supported by this edit route",
        ));
    }
    let request = ThroughCutRequest {
        cut: ThroughCut {
            contour: contour.clone(),
            operation_id,
            entity: format!("F{sketch_id}:{}", input.curve),
            centre: input.centre.clone(),
            radius: input.radius,
        },
        sketch_feature: sketch_id.to_string(),
        entities: vec![input.curve],
        upper: input.upper,
    };
    apply_through_cut(
        &mut feature,
        request,
        &contour,
        input.upper,
        identity,
        feature_id,
    )
    .map(Some)
}

fn native_cut_input(
    feature: &NativeFeature,
    sketch: &Value,
    frame: [[f64; 3]; 4],
    depth: f64,
) -> Result<NativeCutInput, PluginError> {
    let (curve, local_centre, radius) = sketch_circle(sketch)?;
    let envelope =
        solidcraft_trivariate::tolerance::host_match(solidcraft_trivariate::tolerance::QUANTUM)
            .map_err(|e| bad("plane", e))?;
    let envelope = envelope.numerator as f64 / envelope.denominator as f64;
    let [origin, x, y, normal] = frame;
    if (normal[2].abs() - 1.0).abs() > 1e-9 || normal[0].abs() > 1e-9 || normal[1].abs() > 1e-9 {
        return Err(bad(
            "plane",
            "a native circular cut is drawn on a top or bottom face of the native body",
        ));
    }
    let height_mm = feature.section().height_mm().map_err(|e| bad("model", e))?;
    let upper = if (origin[2] - height_mm).abs() <= envelope {
        true
    } else if origin[2].abs() <= envelope {
        false
    } else {
        return Err(bad(
            "plane",
            "the sketch plane is not a top or bottom face of the native body",
        ));
    };
    let world = |axis: usize| origin[axis] + local_centre[0] * x[axis] + local_centre[1] * y[axis];
    Ok(NativeCutInput {
        curve,
        centre: [
            quantized_q(world(0), "contour")?,
            quantized_q(world(1), "contour")?,
        ],
        radius: quantized_q(radius, "contour")?,
        depth: quantized_q(depth, "height_mm")?,
        body_height: quantized_q(height_mm, "height_mm")?,
        height_mm,
        entry_origin_z: origin[2],
        upper,
    })
}

fn bind_feature_identity(
    feature: &mut NativeFeature,
    reference: &FeatureReference,
    feature_id: u64,
) -> Result<&'static str, PluginError> {
    let identity = match reference.host_feature {
        Some(host) if host == feature_id => "kept",
        Some(_) => "duplicated",
        None => "bound",
    };
    if identity == "duplicated" {
        let seed = format!("{}|{feature_id}", reference.uuid);
        *feature = feature.duplicate(claim_uuid(&seed)?);
    }
    Ok(identity)
}

fn prepare_blind_pocket_request(
    feature: &NativeFeature,
    input: &NativeCutInput,
    sketch_id: u64,
    contour: &str,
    operation_id: String,
    host_entry_face: Option<String>,
    host_face_name: Option<String>,
    existing_index: Option<usize>,
    feature_id: u64,
) -> Result<(BlindPocketRequest, bool, String), PluginError> {
    if let Some(index) = existing_index {
        return replace_blind_pocket_request(feature, index, input, sketch_id, host_entry_face);
    }
    let host_entry_face = host_entry_face.ok_or_else(|| {
        bad(
            "face",
            "a native blind pocket requires an attached sketch with a persistent entry-face anchor",
        )
    })?;
    let host_face_name = host_face_name.ok_or_else(|| {
        bad(
            "face",
            "a native blind pocket requires an attached sketch with a persistent entry-face identity",
        )
    })?;
    let face_index = face_ordinal(&host_face_name, feature_id)?;
    let entry_face_identity = feature
        .entry_face_identity_for_host_ordinal(face_index)
        .map_err(|e| {
            bad(
                "face",
                format!("could not resolve the selected cap lineage ({e})"),
            )
        })?;
    let pocket_frame = native_pocket_frame(input)?;
    let request = BlindPocketRequest {
        host_entry_face,
        pocket: CircularBlindPocket {
            contour: contour.to_owned(),
            operation_id,
            entity: input.curve.clone(),
            centre: input.centre.clone(),
            radius: input.radius.clone(),
            depth: input.depth.clone(),
            entry: pocket_entry(input.upper),
        },
        frame: pocket_frame,
        sketch_feature: sketch_id.to_string(),
        entities: vec![input.curve.clone()],
        entry_face_identity: entry_face_identity.clone(),
        entry_region: None,
        target_parent_hint: None,
    };
    Ok((request, false, entry_face_identity))
}

fn replace_blind_pocket_request(
    feature: &NativeFeature,
    index: usize,
    input: &NativeCutInput,
    sketch_id: u64,
    host_entry_face: Option<String>,
) -> Result<(BlindPocketRequest, bool, String), PluginError> {
    let existing = feature.edits()[index]
        .operation
        .blind_pocket()
        .ok_or_else(|| bad("model", "blind-pocket history entry is inconsistent"))?;
    if host_entry_face.as_deref() != Some(existing.host_entry_face.as_str()) {
        return Err(bad(
            "face",
            "the sketch no longer references the persistent entry face used by this pocket",
        ));
    }
    let mut request = existing.clone();
    request.pocket.centre = input.centre.clone();
    request.pocket.radius = input.radius.clone();
    request.pocket.depth = input.depth.clone();
    request.pocket.entry = pocket_entry(input.upper);
    request.sketch_feature = sketch_id.to_string();
    request.entities = vec![input.curve.clone()];
    request.pocket.entity = input.curve.clone();
    Ok((request.clone(), true, request.entry_face_identity.clone()))
}

fn native_pocket_frame(input: &NativeCutInput) -> Result<PocketFrame, PluginError> {
    let lower_z = if input.upper {
        input.entry_origin_z - input.height_mm
    } else {
        input.entry_origin_z
    };
    let q = |value: i64| solidcraft_trivariate::exact::bezier::Q::from_integer(value.into());
    Ok(PocketFrame {
        origin: [q(0), q(0), quantized_q(lower_z, "plane")?],
        x_axis: [q(1), q(0), q(0)],
        y_axis: [q(0), q(1), q(0)],
        normal: [q(0), q(0), q(1)],
    })
}

fn pocket_entry(upper: bool) -> PocketEntry {
    if upper {
        PocketEntry::Upper
    } else {
        PocketEntry::Lower
    }
}

fn apply_blind_pocket(
    feature: &mut NativeFeature,
    request: BlindPocketRequest,
    replacing: bool,
    contour: &str,
    upper: bool,
    identity: &str,
    entry_face_identity: String,
    feature_id: u64,
) -> Result<(String, Value), PluginError> {
    let result = if replacing {
        feature.replace_blind_pocket(contour, request)
    } else {
        feature.blind_pocket(request)
    }
    .map_err(|e| {
        bad(
            "contour",
            format!("the trivariate kernel refused the blind pocket ({e}); the body is unchanged"),
        )
    })?;
    let (step, revision, _) = publish(feature, None)?;
    design_tree::refresh(feature, feature_id, &revision);
    let (engine, reason) = engine_report(&result.edit.engine);
    let report = json!({
        "treatment": if replacing { "replaced" } else { "added" },
        "operation": "blind_pocket",
        "edit_engine": engine,
        "partition_change": result.edit.partition_change.name(),
        "fallback_reason": reason,
        "construction": format!("{:?}", result.construction),
        "entry_region": result.entry_region,
        "entry_face_identity": entry_face_identity,
        "target_parent": result.target_parent,
        "contour": contour,
        "cap": if upper { "end" } else { "start" },
        "deleted_parents": result.edit.deleted,
        "created_parents": result.edit.changed,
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
    Ok((step, report))
}

fn apply_through_cut(
    feature: &mut NativeFeature,
    request: ThroughCutRequest,
    contour: &str,
    upper: bool,
    identity: &str,
    feature_id: u64,
) -> Result<(String, Value), PluginError> {
    let result = feature.through_cut(request).map_err(|e| {
        bad(
            "contour",
            format!("the trivariate kernel refused the through cut ({e}); the body is unchanged"),
        )
    })?;
    let (step, revision, _) = publish(feature, None)?;
    design_tree::refresh(feature, feature_id, &revision);
    let (engine, reason) = engine_report(&result.edit.engine);
    let report = json!({
        "treatment": "added",
        "operation": "through_cut",
        "edit_engine": engine,
        "partition_change": result.edit.partition_change.name(),
        "fallback_reason": reason,
        "contour": contour,
        "cap": if upper { "end" } else { "start" },
        "deleted_parents": result.edit.deleted,
        "created_parents": result.edit.changed,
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
    Ok((step, report))
}

fn is_blind_pocket_depth(
    depth: &solidcraft_trivariate::exact::bezier::Q,
    body_height: &solidcraft_trivariate::exact::bezier::Q,
) -> bool {
    depth < body_height
}

/// The reported engine of an edit and the reason of a fallback.
fn engine_report(engine: &EditEngine) -> (&'static str, Option<String>) {
    match engine {
        EditEngine::NativeParentEdit => ("native_parent_edit", None),
        EditEngine::NativeTopologyEdit => ("native_topology_edit", None),
        EditEngine::SectionRebuild { reason, .. } => ("section_rebuild", Some(reason.clone())),
    }
}

enum CornerAction {
    Stock(String, Vec<String>, Option<bool>),
    Section {
        step: TreatmentStep,
        upper: bool,
        rails: Vec<String>,
    },
}

/// A vertical rail and cap rails must resolve to the *same* sketch
/// corner. Several host fragments of a rail still name one design edge.
fn stock_corner_pick(
    feature: &NativeFeature,
    resolver: &solidcraft_trivariate::section_patches::PickResolver,
    picked: &[(&EdgeRow, [usize; 2], Option<[f64; 3]>)],
    operation: EdgeOperation,
) -> Result<Option<CornerAction>, PluginError> {
    use solidcraft_trivariate::section_patches::NativeOperation;
    let crossed = feature
        .edits()
        .iter()
        .any(|e| matches!(e.operation, NativeOperation::TransverseProfile { .. }));
    if !crossed && picked.len() == 1 {
        return Ok(None);
    }
    let mut corner = None;
    let mut rails = Vec::new();
    for &(edge, faces, point) in picked {
        let Ok(pick) = resolver.resolve(faces) else {
            rails.push((edge, faces, point));
            continue;
        };
        let CornerTarget::Corner {
            contour,
            first,
            second,
        } = pick.target
        else {
            return Ok(None);
        };
        verify_corner(edge, pick.point_mm)?;
        let ids = vec![first, second];
        let key = (contour, ids);
        if corner.as_ref().is_some_and(|prior| prior != &key) {
            return Err(bad(
                "selection",
                "Choisissez les arêtes d’un seul angle à la fois.",
            ));
        }
        corner = Some(key);
    }
    let Some((contour, mut ids)) = corner else {
        return Ok(None);
    };
    if !crossed {
        let cap = cap_target(feature, resolver, &rails, false, false)?;
        if cap.floor
            || cap.contour != contour
            || cap.entities.is_empty()
            || cap.entities.iter().any(|e| !ids.contains(e))
        {
            return Err(bad("selection", "Choisissez les arêtes d’un même sommet."));
        }
        let step = TreatmentStep {
            contour,
            first: ids[0].clone(),
            second: ids[1].clone(),
            operation,
        };
        return Ok(Some(CornerAction::Section {
            step,
            upper: cap.upper,
            rails: cap.entities,
        }));
    }
    ids.sort();
    let cap = if rails.is_empty() {
        None
    } else {
        let cap = cap_target(feature, resolver, &rails, false, false)?;
        if cap.floor || cap.contour != contour || cap.entities != ids {
            return Err(bad(
                "selection",
                "Choisissez la verticale seule ou avec les deux arêtes du dessus ou du dessous qui rejoignent cet angle.",
            ));
        }
        Some(cap.upper)
    };
    Ok(Some(CornerAction::Stock(contour, ids, cap)))
}

#[derive(PartialEq, Eq)]
struct CapTarget {
    entities: Vec<String>,
    contour: String,
    upper: bool,
    floor: bool,
}

/// Resolve sketch identities on one cap. Only an explicit whole-contour
/// request or a complete pick set may omit the individual entity IDs.
fn cap_target(
    feature: &NativeFeature,
    resolver: &solidcraft_trivariate::section_patches::PickResolver,
    picked: &[(&EdgeRow, [usize; 2], Option<[f64; 3]>)],
    whole_cap_contour: bool,
    tangent: bool,
) -> Result<CapTarget, PluginError> {
    let mut target = None;
    let mut covered = std::collections::BTreeSet::new();
    for (edge, faces, witness) in picked {
        let selection = if let Some(pick) = resolver
            .resolve_pocket_floor(*faces)
            .map_err(|e| bad("selection", e))?
        {
            verify_floor_circle(edge, *witness, pick)?;
            // Each derived arc belongs to the single circular sketch entity.
            CapTarget {
                entities: vec![],
                contour: pick.contour.clone(),
                upper: pick.upper,
                floor: true,
            }
        } else if let Some(contour) = resolver.transverse_opening(feature, *faces) {
            if !whole_cap_contour {
                return Err(bad(
                    "selection",
                    "Pour cette ouverture latérale, cochez « Traiter le contour entier ». Le traitement d’un tronçon isolé reste indisponible.",
                ));
            }
            let (_, cut) = feature
                .transverse_profile(contour)
                .ok_or_else(|| bad("selection", "Profil latéral introuvable."))?;
            if ![edge.start, edge.end]
                .iter()
                .all(|p| p.is_some_and(|v| cut.on_entry_plane(v)))
                || witness.is_some_and(|v| !cut.on_entry_plane(v))
            {
                return Err(bad(
                    "selection",
                    "Cette arête n’est plus dans le plan de l’ouverture sélectionnée.",
                ));
            }
            CapTarget {
                entities: vec![],
                contour: contour.into(),
                upper: true,
                floor: false,
            }
        } else {
            let pick = resolver.resolve_cap(*faces).map_err(|e| {
                bad("selection", format!("Sélectionnez une arête verticale, le contour d’une face d’extrémité ou le cercle du fond d’une poche native ({e})."))
            })?;
            verify_cap_edge(
                edge,
                if pick.upper {
                    feature.section().height_mm().map_err(|e| bad("model", e))?
                } else {
                    0.0
                },
            )?;
            covered.insert(pick.entity);
            CapTarget {
                entities: vec![],
                contour: pick.contour,
                upper: pick.upper,
                floor: false,
            }
        };
        if target
            .as_ref()
            .is_some_and(|previous| previous != &selection)
        {
            return Err(bad(
                "selection",
                "Les arêtes sélectionnées appartiennent à plusieurs contours. Sélectionnez uniquement les arêtes d’un même bord.",
            ));
        }
        target = Some(selection);
    }
    let mut target = target.ok_or_else(|| bad("selection", "no edge selected"))?;
    if target.floor {
        return Ok(target);
    }
    let required = resolver.contour_entities(&target.contour);
    let missing = required.iter().filter(|e| !covered.contains(*e)).count();
    if missing > 0 && !whole_cap_contour {
        let picks: Vec<_> = covered.into_iter().collect();
        let chain = feature
            .cap_chain(&target.contour, target.upper, &picks, tangent)
            .map_err(|e| {
                bad(
                    "selection",
                    format!("Impossible de vérifier les raccords du contour ({e})."),
                )
            })?;
        if !chain.iter().all(|id| required.contains(id)) {
            return Err(bad(
                "selection",
                "Les identités des arêtes du contour sont ambiguës.",
            ));
        }
        if chain.len() < required.len() {
            target.entities = chain;
        }
    }
    Ok(target)
}

/// Endpoints of the *identified* B-rep arc must lie on its native floor circle.
fn verify_floor_circle(
    edge: &EdgeRow,
    witness: Option<[f64; 3]>,
    pick: &solidcraft_trivariate::section_patches::PocketFloorPick,
) -> Result<(), PluginError> {
    let envelope =
        solidcraft_trivariate::tolerance::host_match(solidcraft_trivariate::tolerance::QUANTUM)
            .map_err(|e| bad("selection", e))?;
    let tol = envelope.numerator as f64 / envelope.denominator as f64;
    let in_plane = |p: [f64; 3]| {
        (0..3)
            .map(|k| (p[k] - pick.centre_mm[k]) * pick.normal[k])
            .sum::<f64>()
            .abs()
            <= tol
    };
    let valid = witness.is_none_or(in_plane)
        && [edge.start, edge.end].into_iter().all(|p| {
            p.is_some_and(|p| {
                let d = std::array::from_fn::<_, 3, _>(|k| p[k] - pick.centre_mm[k]);
                let r = d.iter().map(|a| a * a).sum::<f64>().sqrt();
                in_plane(p) && (r - pick.radius_mm).abs() <= tol
            })
        });
    if valid {
        Ok(())
    } else {
        Err(bad(
            "selection",
            "L’arête sélectionnée ne correspond plus au cercle de fond de la poche. Sélectionnez le bord sur le corps actuel.",
        ))
    }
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

    #[test]
    fn only_a_single_authored_circle_uses_the_circular_operator() {
        let classify = |curves| authored_circle(&serde_json::json!({"curves": curves})).is_some();
        let circle = serde_json::json!({"type": "circle"});
        let line = serde_json::json!({"type": "line"});
        assert!(classify(vec![
            circle.clone(),
            serde_json::json!({"type":"line","link":"j1"})
        ]));
        assert!(!classify(vec![line.clone(); 4]));
        assert!(!classify(vec![
            line.clone(),
            serde_json::json!({"type":"arc"})
        ]));
        assert!(!classify(vec![serde_json::json!({"type":"spline"})]));
        assert!(!classify(vec![line, circle]));
    }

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
    fn native_floor_witness_checks_circle_and_plane_on_fifty_poses() {
        use solidcraft_trivariate::section_patches::PocketFloorPick;
        let mut seed = 7521u32;
        for i in 0..50 {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            let centre = [
                f64::from(seed % 301),
                -f64::from(seed % 173),
                f64::from(seed % 31),
            ];
            let radius = f64::from(1 + seed % 43) / 8.0;
            let axis = i % 3;
            let mut normal = [0.; 3];
            normal[axis] = if i % 2 == 0 { 1. } else { -1. };
            let pick = PocketFloorPick {
                contour: format!("circle-{i}"),
                upper: i % 2 == 0,
                centre_mm: centre,
                normal,
                radius_mm: radius,
            };
            let mut a = centre;
            let mut b = centre;
            a[(axis + 1) % 3] += radius;
            b[(axis + 2) % 3] -= radius;
            let arc = edge(a, b);
            assert!(verify_floor_circle(&arc, Some(a), &pick).is_ok());
            let mut stale = a;
            stale[axis] += radius;
            assert!(verify_floor_circle(&arc, Some(stale), &pick).is_err());
            assert!(verify_floor_circle(&edge(centre, b), None, &pick).is_err());
        }
    }

    #[test]
    fn face_names_resolve_only_for_the_import_feature() {
        assert_eq!(face_ordinal("F3:face:12", 3).unwrap(), 12);
        assert!(face_ordinal("F4:face:12", 3).is_err());
        assert!(face_ordinal("F3:face:x", 3).is_err());
    }

    #[test]
    fn finite_depth_classification_uses_exact_quantized_comparison() {
        use solidcraft_trivariate::exact::bezier::Q;

        let body_height = Q::new(5_000_000.into(), 1_000_000.into());
        let just_short = Q::new(4_999_999.into(), 1_000_000.into());
        let exactly_full = Q::new(5_000_000.into(), 1_000_000.into());
        let past_full = Q::new(5_000_001.into(), 1_000_000.into());

        assert!(is_blind_pocket_depth(&just_short, &body_height));
        assert!(!is_blind_pocket_depth(&exactly_full, &body_height));
        assert!(!is_blind_pocket_depth(&past_full, &body_height));
    }

    #[test]
    fn host_cut_fallback_refuses_incomplete_or_native_body_inventory() {
        let native_reference =
            solidcraft_trivariate::json::parse(&format!(r#"{{"schema":"{}"}}"#, REFERENCE_SCHEMA))
                .unwrap();
        let step = embed_model_in_step(
            "ISO-10303-21;\nDATA;\n#1=THING();\nENDSEC;\n",
            &native_reference,
        )
        .unwrap();
        let native_inventory = json!({"bodies":[{"body":"target","features":[{"step":step}]}]});
        let plain_inventory = json!({"bodies":[{"body":"target","features":[]}]});
        assert!(
            ensure_host_cut_fallback_allowed_from_inventory(&native_inventory, "target")
                .unwrap_err()
                .to_string()
                .contains("no host Boolean was attempted")
        );
        assert!(
            ensure_host_cut_fallback_allowed_from_inventory(&plain_inventory, "target").is_ok()
        );
        assert!(ensure_host_cut_fallback_allowed_from_inventory(&json!({}), "target").is_err());
        assert!(
            ensure_host_cut_fallback_allowed_from_inventory(&json!({"bodies":[]}), "target")
                .is_err()
        );
        assert!(
            ensure_host_cut_fallback_allowed_from_inventory(
                &json!({"bodies":[{"body":"target"}]}),
                "target"
            )
            .is_err()
        );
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
