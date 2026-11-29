//! Reproduce face-profile charts directly from their persisted local geometry.
use crate::{
    face_profile_extrusion::{self, FaceProfileExtrusion},
    json::{object, Json},
};

fn coords<const N: usize>(j: &Json) -> Result<[f64; N], &'static str> {
    j.items()?
        .iter()
        .map(Json::number)
        .collect::<Result<Vec<f64>, _>>()?
        .try_into()
        .map_err(|_| "wrong coordinate dimension")
}

pub(crate) fn build_recipe(j: &Json) -> Result<Json, &'static str> {
    j.keys(&[
        "family",
        "operation",
        "bounds_mm",
        "thickness_mm",
        "depth_mm",
        "tolerance_mm",
        "frame",
        "spans",
    ])?;
    if j.field("family")?.text()? != "face_profile_extrusion_v1" {
        return Err("wrong face-profile recipe family");
    }
    let bounds = j
        .field("bounds_mm")?
        .items()?
        .iter()
        .map(coords)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "expected two face intervals")?;
    let frame = j
        .field("frame")?
        .items()?
        .iter()
        .map(coords)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "expected origin and three frame axes")?;
    let spans = j
        .field("spans")?
        .items()?
        .iter()
        .map(|s| s.items()?.iter().map(coords).collect())
        .collect::<Result<Vec<_>, _>>()?;
    face_profile_extrusion::build(&FaceProfileExtrusion {
        bounds,
        frame,
        spans,
        thickness: j.field("thickness_mm")?.number()?,
        depth: j.field("depth_mm")?.number()?,
        operation: j.field("operation")?.text()?.to_owned(),
        tolerance: j.field("tolerance_mm")?.number()?,
    })
}

pub(crate) fn build_recipe_v2(j: &Json) -> Result<Json, &'static str> {
    j.keys(&[
        "family",
        "operation_id",
        "operation",
        "bounds_mm",
        "thickness_mm",
        "depth_mm",
        "tolerance_mm",
        "frame",
        "spans",
    ])?;
    if j.field("family")?.text()? != face_profile_extrusion::LINEAGE_FAMILY {
        return Err("wrong face-profile lineage recipe family");
    }
    let bounds = j
        .field("bounds_mm")?
        .items()?
        .iter()
        .map(coords)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "expected two face intervals")?;
    let frame = j
        .field("frame")?
        .items()?
        .iter()
        .map(coords)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "expected origin and three frame axes")?;
    let mut spans = Vec::new();
    let mut entity_ids = Vec::new();
    for span in j.field("spans")?.items()? {
        span.keys(&["entity_id", "controls"])?;
        entity_ids.push(span.field("entity_id")?.text()?.to_owned());
        spans.push(
            span.field("controls")?
                .items()?
                .iter()
                .map(coords)
                .collect::<Result<Vec<_>, _>>()?,
        );
    }
    let extrusion = FaceProfileExtrusion {
        bounds,
        frame,
        spans,
        thickness: j.field("thickness_mm")?.number()?,
        depth: j.field("depth_mm")?.number()?,
        operation: j.field("operation")?.text()?.to_owned(),
        tolerance: j.field("tolerance_mm")?.number()?,
    };
    face_profile_extrusion::build_with_lineage(
        &extrusion,
        j.field("operation_id")?.text()?,
        &entity_ids,
    )
}

pub(crate) fn audit(model: &Json) -> Result<Json, &'static str> {
    let source = model.field("source_recipe")?;
    let rebuilt = if source.field("family")?.text()? == face_profile_extrusion::LINEAGE_FAMILY {
        build_recipe_v2(source)?
    } else {
        build_recipe(source)?
    };
    if rebuilt != *model {
        return Err("face profile metadata or geometry differs from reconstructed model");
    }
    Ok(object([
        ("status", Json::String("valid".into())),
        (
            "method",
            Json::String("certified_face_profile_extrusion".into()),
        ),
        (
            "determinant_lower_bound_mm3",
            model.field("determinant_lower_bound_mm3")?.clone(),
        ),
        (
            "blocks",
            Json::Number(model.field("blocks")?.items()?.len().to_string()),
        ),
    ]))
}
