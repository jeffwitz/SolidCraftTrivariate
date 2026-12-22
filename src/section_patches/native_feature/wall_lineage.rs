//! A through wall is a set of regions, not a parent ID, face ordinal or
//! nearest circle. Keep the saved operation, role and curve together.
use super::{CutReport, NativeFeature, NativeOperation, Result, SectionSource};
use crate::{
    exact::bezier::Q,
    json::Json,
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    section_patches::ThroughCut,
};
use std::collections::BTreeSet;

fn matches_source(r: &DesignBoundaryRegion, operation: &str, entity: &str) -> bool {
    r.lineage.field("operation_id").and_then(Json::text) == Ok(operation)
        && r.lineage.field("sketch_entity_id").and_then(Json::text) == Ok(entity)
}

fn through(r: &DesignBoundaryRegion) -> bool {
    r.lineage.field("role").and_then(Json::text) == Ok("through_wall")
}

// Single-entity circular cuts. Ignore contact faces of a chamfer or fillet,
// even on builders that keep those faces under the same wall feature.
pub(super) fn check_cut(body: &NurbsBody, cut: &ThroughCut) -> Result<()> {
    cut.validate_source()?;
    let wall = format!("feature/{}/wall", cut.contour);
    let mut found = false;
    for r in body.boundary_regions.iter().filter(|r| through(r)) {
        let same = matches_source(r, &cut.operation_id, &cut.entity);
        if same != (r.feature == wall) {
            return Err("through_cut_wall_lineage_mismatch");
        }
        found |= same;
    }
    if !found {
        return Err("through_cut_wall_missing");
    }
    Ok(())
}

// Local cavities and an already selected upper rim follow the same source
// curves, even when a floor turns a through wall into a pocket or vice versa.
pub(super) fn sweep_sources(body: &NurbsBody) -> Result<BTreeSet<(&str, &str, &str)>> {
    let mut ids = BTreeSet::new();
    for r in &body.boundary_regions {
        if matches!(
            r.lineage.field("role").and_then(Json::text),
            Ok("through_wall" | "pocket_wall")
        ) {
            ids.insert((
                r.feature.as_str(),
                r.lineage.field("operation_id")?.text()?,
                r.lineage.field("sketch_entity_id")?.text()?,
            ));
        }
    }
    if ids.is_empty() {
        return Err("missing sweep wall source");
    }
    Ok(ids)
}

impl NativeFeature {
    /// Resolve an authored through-wall curve within this feature UUID.
    /// Return all current pieces, never an old host or parent ordinal.
    pub fn through_wall_regions(
        &self,
        operation: &str,
        entity: &str,
    ) -> Result<Vec<&DesignBoundaryRegion>> {
        let mut pieces = vec![];
        let mut wall = None;
        for face in &self.body().boundary_regions {
            if through(face) && matches_source(face, operation, entity) {
                if wall
                    .replace(&face.feature)
                    .is_some_and(|id| id != &face.feature)
                {
                    return Err("ambiguous_through_wall_source");
                }
                pieces.push(face);
            }
        }
        if pieces.is_empty() {
            return Err("through_cut_wall_missing");
        }
        Ok(pieces)
    }

    /// Move and resize an existing typed through circle. Replay all dependent
    /// edits on a private history before changing the current revision.
    pub fn edit_through_circle(
        &mut self,
        operation: &str,
        entity: &str,
        centre: [Q; 2],
        radius: Q,
    ) -> Result<CutReport> {
        let mut found = self.edits().iter().enumerate().filter_map(|(i, e)| {
            let request = e.operation.cut()?;
            (request.cut.operation_id == operation && request.cut.entity == entity)
                .then_some((i, request))
        });
        let (index, old) = found
            .next()
            .ok_or("native_feature_unknown_through_circle")?;
        if found.next().is_some() {
            return Err("ambiguous_through_wall_source");
        }
        check_cut(self.body(), &old.cut)?;
        let mut request = old.clone();
        request.cut.centre = centre;
        request.cut.radius = radius;
        let mut next = self.edit_state()?;
        next.replace_operation(
            index,
            NativeOperation::ThroughCut { request },
            Some(&SectionSource(&self.section)),
        )?;
        let edit = next.edits()[index].clone();
        check_cut(next.body(), &old.cut)?;
        self.history = next;
        Ok(CutReport { index, edit })
    }
}
