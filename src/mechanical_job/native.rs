//! Prepare a regular rational Q2 analysis view of a persisted CAD operation sequence.
use super::{n, text};
use crate::{
    complex_audit::{audit_native_model, require_analysis_regularity, ComplexAudit},
    json::{object, Json},
    nurbs_body::NurbsBody,
    section_patches::NativeFeature,
};

struct ReplayedView {
    view: Json,
    complex: ComplexAudit,
    receipt: Json,
}

fn replay(model: &Json) -> Result<ReplayedView, &'static str> {
    let feature = NativeFeature::from_json(model)?;
    let rebuilt = feature.definition_body()?;
    if rebuilt.to_json() != *model.field("body")? {
        return Err("native mechanical definition does not reproduce the stored body");
    }
    if rebuilt
        .parents
        .iter()
        .any(|p| p.degrees.iter().any(|d| !(1..=2).contains(d)))
    {
        return Err("native mechanics requires degree at most two on every analysis axis");
    }
    let mut view = rebuilt
        .conforming_view()
        .map_err(|_| "native body has no supported conforming analysis view")?;
    let complex = audit_native_model(&view)?;
    require_analysis_regularity(&complex)?;
    if let Json::Object(fields) = &mut view {
        fields.insert("schema".into(), model.field("schema")?.clone());
    }
    let receipt = object([
        (
            "method",
            text("replayed_native_feature_regular_conforming_view"),
        ),
        ("status", text("valid")),
        ("parents", n(rebuilt.parents.len())),
        ("analysis_cells", n(complex.blocks.len())),
        ("body_digest", model.field("body_digest")?.clone()),
    ]);
    Ok(ReplayedView {
        view,
        complex,
        receipt,
    })
}

pub(super) fn mechanical_view(model: &Json) -> Result<(Json, Json), &'static str> {
    let verified = replay(model)?;
    Ok((verified.view, verified.receipt))
}

/// Return one exact rational quadratic Bézier patch per conforming analysis cell.
/// Geometry validity comes from the replayed feature definition. Strict map
/// regularity is checked independently on its temporary analysis view.
pub fn native_q2_analysis_body(model: &Json) -> Result<NurbsBody, &'static str> {
    let mut verified = replay(model)?;
    // The exported analysis cells have distinct IDs. Preserve the CAD
    // parent-region provenance separately from their new region identities.
    let Json::Object(fields) = &mut verified.view else {
        return Err("invalid conforming view");
    };
    let Some(Json::Array(faces)) = fields.get_mut("design_faces") else {
        return Err("conforming view lacks design faces");
    };
    for face in faces {
        let Json::Object(f) = face else {
            return Err("invalid design face");
        };
        let source = f
            .remove("parent_region")
            .ok_or("missing source parent region")?;
        if f.insert("analysis_source_region".into(), source).is_some() {
            return Err("analysis source region already defined");
        }
    }
    let mut body = NurbsBody::from_audited_legacy(&verified.view, &verified.complex)?;
    for cell in &mut body.parents {
        for axis in 0..3 {
            *cell = cell
                .elevate_degree(axis, 2)
                .map_err(|_| "exact Q2 cell elevation failed")?;
        }
    }
    body.validate_structure()?;
    Ok(body)
}
