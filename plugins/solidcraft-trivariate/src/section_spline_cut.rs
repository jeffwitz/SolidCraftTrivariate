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
    Ok((
        step,
        json!({"treatment":if existing.is_some() {"replaced"} else {"added"},"operation":if depth<h {"blind_pocket"} else {"through_cut"},
      "edit_engine":"section_rebuild","partition_change":"repartitioned","construction":"section_rings",
      "contour":contour,"parents":parents,"uuid":feature.uuid(),"revision":revision,
      "identity":identity,"source_feature_id":feature_id,"kernel":"trivariate","planner":"rings",
      "body_status":"native","operand_schema":REFERENCE_SCHEMA}),
    ))
}
