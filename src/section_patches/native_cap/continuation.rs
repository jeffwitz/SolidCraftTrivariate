//! Check earlier contact rails in the original extrusion coordinate.
use super::*;

pub(super) fn physical_chamfer(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
    ids: &[String],
) -> Result<bool> {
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
            if matches!(operation, EdgeOperation::Fillet { .. }) {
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
                if (&e.z[usize::from(upper)] - start).abs() > b {
                    return Err("partial_cap_chamfer_inside_fillet");
                }
            }
        }
    }
    Ok(already)
}
