//! The crossing owns a *complete* definition, never an analysed prefix.
use super::*;
use crate::section_patches::{orthogonal_crossing, EditEngine, PartitionChange};

pub(super) const CONTEXT: &str = "compiled-orthogonal-crossing:exact-closed-50";

impl NativeFeature {
    /// Explicit Rust-only compilation of the complete section and lateral cut.
    /// Rectangular stock, disjoint through openings and one blind side cut.
    /// A longitudinal edge can be a rational graph over the across-entry
    /// coordinate. No intermediate ring body and no fallback policy.
    pub fn compile_orthogonal_crossing(
        uuid: String,
        base: Json,
        request: TransverseProfileRequest,
    ) -> Result<Self> {
        if uuid.trim().is_empty() {
            return Err("empty compiled feature identity");
        }
        let body = orthogonal_crossing::compile(&base, &request)?;
        // Validate the original intervals before normalizing their spelling.
        let base = design_tree::canonical_through_extents(&base)?;
        // Describes adding the authored cut to the definition, not the delta
        // of a later dimension edit. No legacy prefix is materialized.
        let cut = NativeEdit {
            operation: NativeOperation::TransverseProfile { request },
            engine: EditEngine::NativeTopologyEdit,
            partition_change: PartitionChange::Repartitioned,
            changed: body.parents.iter().map(|p| p.id.clone()).collect(),
            deleted: vec![],
        };
        let feature = Self {
            uuid,
            section: SectionHistory::definition(base, true),
            history: NativeHistory::restore(vec![cut], body)?,
        };
        feature.design_rows()?;
        Ok(feature)
    }

    pub(super) fn read_crossing(value: &Json) -> Result<Self> {
        let [cut] = value.field("edits")?.items()? else {
            return Err("expected one crossing edit");
        };
        let NativeOperation::TransverseProfile { request } = edit_from_json(cut)?.operation else {
            return Err("expected a lateral crossing request");
        };
        let feature = Self::compile_orthogonal_crossing(
            value.field("uuid")?.text()?.into(),
            value.field("section")?.field("base")?.clone(),
            request,
        )?;
        if &feature.to_json() != value {
            return Err("compiled orthogonal crossing revision mismatch");
        }
        Ok(feature)
    }

    pub(super) fn lateral_request(&self) -> Result<&TransverseProfileRequest> {
        match self.edits() {
            [NativeEdit {
                operation: NativeOperation::TransverseProfile { request },
                ..
            }] => Ok(request),
            _ => Err("missing crossing edit"),
        }
    }

    pub(super) fn deform_crossing(
        &self,
        base: Json,
        request: TransverseProfileRequest,
    ) -> Result<Self> {
        let next = Self::compile_orthogonal_crossing(self.uuid.clone(), base, request)?;
        let (a, b) = (self.body(), next.body());
        // Each parent is one axial run, with one interval per occupied tile.
        // Equal knots and domains preserve the fine graph, including all
        // partial joins. Only the numerical source intervals may change.
        let parents = a.parents.len() == b.parents.len()
            && a.parents.iter().zip(&b.parents).all(|(p, q)| {
                p.id == q.id && p.degrees == q.degrees && p.shape == q.shape && p.knots == q.knots
            });
        let owners = a.boundary_regions.len() == b.boundary_regions.len()
            && a.boundary_regions
                .iter()
                .zip(&b.boundary_regions)
                .all(|(r, s)| {
                    r.region == s.region
                        && r.feature == s.feature
                        && r.lineage == s.lineage
                        && r.metadata.field("source_parameter_axis").ok()
                            == s.metadata.field("source_parameter_axis").ok()
                });
        if !parents || a.interfaces != b.interfaces || !owners {
            return Err("orthogonal edit changes connectivity or ownership");
        }
        Ok(next)
    }
}
