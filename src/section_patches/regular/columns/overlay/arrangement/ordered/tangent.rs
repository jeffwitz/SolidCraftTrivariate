//! Offline geometry audit for a vanishing material angle at a height step.
//! A trial wall can be displaced only on its common, internal height.
//! Its exposed span is restored before a body can leave this module.
use super::*;
use crate::{
    nurbs_body::WideNurbsBody,
    section_patches::{
        certify_vertex_spans,
        solidcraft_columns::{
            ordered_with_enclosure,
            units::{self, Frame},
        },
        SimpleVertex,
    },
    tolerance::COLUMN_RELATIVE,
};
mod curvature;
mod restore;
mod station;

/// No host selection or additional finish can inherit this review.
pub struct TangentReview {
    pub body: WideNurbsBody,
    pub isolated: Vec<SimpleVertex>,
}

fn relative() -> Q {
    Q::new(
        COLUMN_RELATIVE.numerator.into(),
        COLUMN_RELATIVE.denominator.into(),
    )
}

/// Opt-in recovery on the original quantized supports.
pub fn tangent_review(export: &Json) -> Result<TangentReview> {
    let (input, frame) = units::normalize(export)?;
    let (features, bound) = ordered_with_enclosure(&input)?;
    if bound.is_some() {
        return Err("cannot combine a profile repair with a tangency adjustment".into());
    }
    let Prepared {
        skeleton,
        loops,
        ids,
        sources,
        ..
    } = prepare_loops(&features, false, false)?;
    let mut placed = vec![];
    let (mut regions, shared) = boundary(&features, &loops, &ids, true, Some((None, &mut placed)))?;
    if !placed.is_empty() {
        return Err("tip review requires exact remaining intersections".into());
    }
    let mut edits = station::identify(&mut regions)?;
    if edits.is_empty() {
        return Err("no closing angle on a shared wall".into());
    }
    let mut columns = vec![];
    for (band, edges) in regions {
        columns.extend(cells(&skeleton, band, edges)?);
    }
    let joined = assemble_recording(columns, shared, sources, false, true, true, |walls| {
        station::locate(&mut edits, walls, &frame)
    })?;
    let (intermediate, _) = physical(joined, vec![], &frame, None)?;
    let mut body = intermediate.body;
    restore::apply(&mut body, &edits)?;
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    let isolated = match certify_vertex_spans(&body) {
        Ok(v) => v,
        Err(first) => {
            if !curvature::balance(&mut body, &edits)? {
                return Err(format!("transition determinant: {first}"));
            }
            body.validate_structure()?;
            body.validate_interface_orientation()?;
            certify_vertex_spans(&body).map_err(|e| {
                format!("transition determinant: {first}, after mixed derivative: {e}")
            })?
        }
    };
    Ok(TangentReview { body, isolated })
}
