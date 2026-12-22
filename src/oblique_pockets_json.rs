//! Exchange and closed-domain certification of the bounded oblique pocket experiment.
use crate::{
    bracket_audit::BracketCertificate,
    bracket_json::{design, encode_blocks, topology},
    json::{object, Json},
    oblique_pockets::certify_oblique_pockets,
};

pub(crate) const FAMILY: &str = "oblique_blind_pockets_v1";
pub(crate) const METHOD: &str = "certified_oblique_blind_pockets";

pub(crate) fn build(recipe: &Json) -> Result<Json, &'static str> {
    let certified = certify_oblique_pockets(recipe)?;
    let blocks = certified.blocks;
    let incidence = certified.incidence;
    let lower = certified.determinant_lower_bound_mm3;
    // Keep v1's persisted piece handles. Source bindings are derived and
    // audited from the complete saved recipe, never a second authority.
    let design_faces = incidence
        .exterior
        .iter()
        .map(|side| {
            (
                side.clone(),
                format!(
                    "{}:{}{}",
                    side.block,
                    ["u", "v", "w"][side.axis],
                    u8::from(side.upper)
                ),
            )
        })
        .collect();
    let cert = BracketCertificate {
        incidence,
        determinant_lower_bound_mm3: lower,
        radial_error_upper_mm: 0.,
        design_faces,
    };
    Ok(object([
        ("schema", Json::String(FAMILY.into())),
        ("recipe", recipe.clone()),
        ("blocks", encode_blocks(blocks)),
        ("topology", topology(&cert.incidence)),
        ("design_faces", design(&cert)),
        (
            "determinant_lower_bound_mm3",
            Json::Number(lower.to_string()),
        ),
    ]))
}

pub(crate) fn audit(model: &Json) -> Result<Json, &'static str> {
    if build(model.field("recipe")?)? != *model {
        return Err("oblique pocket model differs from its certified construction");
    }
    let count =
        |j: &Json| -> Result<Json, &'static str> { Ok(Json::Number(j.items()?.len().to_string())) };
    let topology = model.field("topology")?;
    Ok(object([
        ("method", Json::String(METHOD.into())),
        ("status", Json::String("valid".into())),
        ("blocks", count(model.field("blocks")?)?),
        ("shared_faces", count(topology.field("interfaces")?)?),
        ("exterior_sides", count(topology.field("exterior")?)?),
        (
            "determinant_lower_bound_mm3",
            model.field("determinant_lower_bound_mm3")?.clone(),
        ),
    ]))
}
