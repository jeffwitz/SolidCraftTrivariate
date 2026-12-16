//! An attached sketch maps its homogeneous XY controls to the stock's
//! section coordinates. The library certifies, constructs and replays it.
use super::*;

fn contour_id(sketch_id: u64, anchor: &str, upper: bool) -> String {
    let digest = solidcraft_trivariate::digest::sha256_hex(anchor.as_bytes());
    format!(
        "F{sketch_id}-profile-{}-{digest}",
        if upper { "top" } else { "bottom" }
    )
}

fn transverse_id(sketch_id: u64, anchor: &str) -> String {
    format!(
        "F{sketch_id}-side-profile-{}",
        solidcraft_trivariate::digest::sha256_hex(anchor.as_bytes())
    )
}

pub(super) fn existing_transverse<'a>(
    feature: &'a NativeFeature,
    sketch_id: u64,
    anchor: &str,
) -> Option<&'a solidcraft_trivariate::section_patches::TransverseProfileRequest> {
    let contour = transverse_id(sketch_id, anchor);
    let (_, request) = feature.transverse_profile(&contour)?;
    (request.sketch_feature == sketch_id.to_string() && request.host_entry_face == anchor)
        .then_some(request)
}

pub(super) fn existing_entry(
    feature: &NativeFeature,
    sketch_id: u64,
    anchor: &str,
) -> Result<Option<bool>, PluginError> {
    let recipe = feature.section().recipe().map_err(|e| bad("model", e))?;
    let ops = recipe
        .field("operations")
        .and_then(|v| v.items())
        .map_err(|e| bad("model", e))?;
    for upper in [true, false] {
        let contour = contour_id(sketch_id, anchor, upper);
        if ops
            .iter()
            .any(|op| op.field("id").and_then(|v| v.text()) == Ok(&contour))
        {
            return Ok(Some(upper));
        }
    }
    Ok(None)
}

pub(super) fn apply(
    mut feature: NativeFeature,
    reference: &FeatureReference,
    feature_id: u64,
    sketch: &Value,
    sketch_id: u64,
    frame: [[f64; 3]; 4],
    depth: f64,
    host_face: Option<&str>,
    host_anchor: Option<&str>,
) -> Result<(String, Value), PluginError> {
    let face = host_face.ok_or_else(|| {
        bad(
            "face",
            "attach the spline sketch to an exterior cap of the native stock",
        )
    })?;
    let anchor = host_anchor.ok_or_else(|| bad("face", "missing persistent face anchor"))?;
    let saved: Value = serde_json::from_str(anchor).map_err(|e| bad("face", e))?;
    if saved
        .pointer("/anchor/path")
        .and_then(Value::as_array)
        .is_some_and(|p| !p.is_empty())
    {
        return Err(bad(
            "face",
            "placed component sketches require a verified world transform",
        ));
    }
    if lateral_sketch(&frame) {
        return transverse(
            feature, reference, feature_id, sketch, sketch_id, frame, depth, face, anchor,
        );
    }
    let existing = existing_entry(&feature, sketch_id, anchor)?;
    let recipe = feature.section().recipe().map_err(|e| bad("model", e))?;
    let base = recipe
        .field("base_operation_id")
        .and_then(|v| v.text())
        .map_err(|e| bad("model", e))?;
    let upper = if let Some(previous) = existing {
        previous
    } else {
        let ordinal = face_ordinal(face, feature_id)?;
        let identity = feature
            .entry_face_identity_for_host_ordinal(ordinal)
            .map_err(|e| bad("face", e))?;
        let semantic: Value = serde_json::from_str(&identity).map_err(|e| bad("face", e))?;
        if semantic.get(0).and_then(Value::as_str) != Some(base) {
            return Err(bad("face", "the entry must belong to the stock extrusion"));
        }
        match semantic.get(1).and_then(Value::as_str) {
            Some("cap_end") => true,
            Some("cap_start") => false,
            _ => return Err(bad("face", "the selected face is not an extrusion cap")),
        }
    };
    let h = feature.section().height_mm().map_err(|e| bad("model", e))?;
    let role = if upper { "cap_end" } else { "cap_start" };
    if !feature.body().boundary_regions.iter().any(|r| {
        r.lineage.field("operation_id").and_then(|v| v.text()) == Ok(base)
            && r.lineage.field("role").and_then(|v| v.text()) == Ok(role)
    }) {
        return Err(bad(
            "face",
            "the original extrusion cap is absent in this revision",
        ));
    }
    let [o, x, y, _] = frame;
    if quantized_q(x[2], "plane")? != quantized_q(0.0, "plane")?
        || quantized_q(y[2], "plane")? != quantized_q(0.0, "plane")?
    {
        return Err(bad(
            "plane",
            "the current section planner requires a sketch parallel to its native XY cap",
        ));
    }
    let (mut spans, entities) =
        crate::face_spline::spans_with_entities(sketch).map_err(|e| bad("contour", e))?;
    let entities =
        entities.ok_or_else(|| bad("sketch", "spline cut needs stable curve identities"))?;
    let target_z = quantized_q(if upper { h } else { 0.0 }, "plane")?;
    for p in spans.iter_mut().flatten() {
        let [a, b, w] = *p;
        if !w.is_finite()
            || w <= 0.0
            || quantized_q(o[2] + (x[2] * a + y[2] * b) / w, "plane")? != target_z
        {
            return Err(bad(
                "plane",
                "the sketch does not lie on the resolved native cap",
            ));
        }
        *p = [
            o[0] * w + x[0] * a + y[0] * b,
            o[1] * w + x[1] * a + y[1] * b,
            w,
        ];
    }
    let identity = bind_feature_identity(&mut feature, reference, feature_id)?;
    let contour = contour_id(sketch_id, anchor, upper);
    feature
        .set_profile_cut(&contour, &spans, &entities, depth, upper)
        .map_err(|e| bad("contour", format!("native spline cut refused: {e}")))?;
    let parents = feature.body().parents.len();
    let (step, revision, _) = publish(&feature, None)?;
    design_tree::refresh(&feature, feature_id, &revision);
    Ok((
        step,
        json!({"treatment":if existing.is_some() {"replaced"} else {"added"},"operation":if depth<h {"blind_pocket"} else {"through_cut"},
      "edit_engine":"section_rebuild","partition_change":"repartitioned","construction":"section_rings",
      "contour":contour,"parents":parents,"uuid":feature.uuid(),"revision":revision,
      "identity":identity,"source_feature_id":feature_id,"kernel":"trivariate","planner":"rings",
      "body_status":"native","operand_schema":REFERENCE_SCHEMA}),
    ))
}

/// Translate the attached sketch in its own coordinates. The native kernel
/// verifies the support on every replay and chooses the actual partition.
fn transverse(
    mut feature: NativeFeature,
    reference: &FeatureReference,
    feature_id: u64,
    sketch: &Value,
    sketch_id: u64,
    frame: [[f64; 3]; 4],
    depth: f64,
    face: &str,
    anchor: &str,
) -> Result<(String, Value), PluginError> {
    use solidcraft_trivariate::section_patches::{
        TransverseProfileRequest, closed_profile_from_spans,
    };
    let contour = transverse_id(sketch_id, anchor);
    let existing = existing_transverse(&feature, sketch_id, anchor);
    let replacing = existing.is_some();
    let entry_face_identity = if let Some(previous) = existing {
        previous.entry_face_identity.clone()
    } else {
        feature
            .lateral_entry_for_host_ordinal(face_ordinal(face, feature_id)?)
            .map_err(|e| bad("face", e))?
    };
    let (spans, ids) =
        crate::face_spline::spans_with_entities(sketch).map_err(|e| bad("contour", e))?;
    let ids = ids.ok_or_else(|| {
        bad(
            "contour",
            "the cut needs persistent sketch entity identities",
        )
    })?;
    let profile =
        closed_profile_from_spans(&spans, &ids, &contour).map_err(|e| bad("contour", e))?;
    let qv = |v: [f64; 3]| -> Result<_, PluginError> {
        Ok([
            quantized_q(v[0], "plane")?,
            quantized_q(v[1], "plane")?,
            quantized_q(v[2], "plane")?,
        ])
    };
    let frame = PocketFrame {
        origin: qv(frame[0])?,
        x_axis: qv(frame[1])?,
        y_axis: qv(frame[2])?,
        normal: qv(frame[3])?,
    };
    let request = TransverseProfileRequest {
        contour: contour.clone(),
        profile,
        depth: quantized_q(depth, "height_mm")?,
        frame,
        sketch_feature: sketch_id.to_string(),
        host_entry_face: anchor.to_owned(),
        entry_face_identity,
    };
    let identity = bind_feature_identity(&mut feature, reference, feature_id)?;
    let cut = feature
        .set_local_transverse_profile(request)
        .map_err(|e| bad("contour", transverse_message(e, depth)))?;
    let (step, revision, _) = publish(&feature, None)?;
    design_tree::refresh(&feature, feature_id, &revision);
    Ok((
        step,
        json!({"treatment":if replacing {"replaced"} else {"added"}, "operation":"transverse_profile_cut","edit_engine":"native_topology_edit","partition_change":cut.edit.partition_change.name(),
        "contour":contour,"parents":feature.body().parents.len(),"uuid":feature.uuid(),"revision":revision,"identity":identity,"source_feature_id":feature_id,"kernel":"trivariate","body_status":"native","operand_schema":REFERENCE_SCHEMA}),
    ))
}

fn transverse_message(reason: &str, depth: f64) -> String {
    let message = if reason == "lateral_section_no_certified_separator" {
        "La coupe ne peut être ni séparée ni raccordée au perçage existant. Pour deux splines, le fond doit dépasser entièrement le perçage et conserver une paroi arrière."
    } else if reason == "lateral_section_three_spline_spans_required"
        || reason == "lateral_section_polynomial_required"
    {
        "Sur cette extrusion déjà percée, utilisez un rectangle aligné ou une spline fermée à trois segments polynomiaux."
    } else if reason.contains("intersect")
        || reason.contains("overlap")
        || reason.contains("clearance")
        || reason.contains("disjoint")
        || reason.contains("separat")
    {
        "Impossible de certifier la séparation du contour et des opérations existantes. Éloignez le profil ou réduisez la profondeur."
    } else if reason.contains("frame")
        || reason.contains("plane")
        || reason.contains("support")
        || reason.contains("wall")
    {
        "Le noyau ne peut pas rattacher cette esquisse à une face latérale plane du brut dans son repère actuel."
    } else {
        "Le noyau n’a pas pu construire ou certifier cet enlèvement latéral."
    };
    format!("{message} (profondeur demandée {depth} mm, {reason})")
}
