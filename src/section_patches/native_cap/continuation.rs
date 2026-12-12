//! Check earlier contact rails in the original extrusion coordinate.
use super::*;

pub(super) fn physical_chamfer(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
    ids: &[String],
) -> Result<(bool, Option<Q>)> {
    let mut small = None;
    let upper = selection.upper;
    let [_, b] = sizes(operation)?;
    let tag = if upper { "end" } else { "start" };
    let already = body.boundary_regions.iter().any(|r| {
        let role = r.lineage.field("role").and_then(Json::text).ok();
        let cap = r
            .metadata
            .field("contact_rails")
            .and_then(|c| c.field("cap"))
            .and_then(Json::text)
            .ok();
        r.feature == selection.wall_feature
            && matches!(role, Some("cap_fillet" | "cap_chamfer"))
            && cap == Some(tag)
    });
    if already {
        if ids.is_empty() {
            return Err("native_cap_contour_already_treated");
        }
        for r in &body.boundary_regions {
            if r.feature != selection.wall_feature
                || r.metadata
                    .field("contact_rails")
                    .and_then(|c| c.field("cap"))
                    .and_then(Json::text)
                    != Ok(tag)
            {
                continue;
            }
            let id = r.lineage.field("sketch_entity_id")?.text()?;
            if ids.iter().any(|e| e == id) {
                return Err("native_cap_contour_already_treated");
            }
            if matches!(operation, EdgeOperation::Fillet { .. })
                && r.lineage.field("role")?.text()? != "cap_fillet"
            {
                return Err("partial_cap_distinct_fillet_profiles");
            }
            if r.lineage.field("role")?.text()? == "cap_fillet" {
                let p = body
                    .parents
                    .iter()
                    .find(|p| p.id == r.region.parent_id)
                    .ok_or("native_cap_unknown_parent")?;
                let e = Extrusion::read(p)?;
                let start = e.z_of(&rational(r.region.domain[1][usize::from(!upper)].clone()));
                let radius = (&e.z[usize::from(upper)] - start).abs();
                if matches!(operation, EdgeOperation::Fillet { .. }) {
                    if radius >= b || small.as_ref().is_some_and(|s| s != &radius) {
                        return Err("partial_cap_distinct_fillet_profiles");
                    }
                    small = Some(radius);
                } else if radius > b {
                    return Err("partial_cap_chamfer_inside_fillet");
                }
            }
        }
    }
    Ok((already, small))
}
