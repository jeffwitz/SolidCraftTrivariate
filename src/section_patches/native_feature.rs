//! A native 2.5D feature: the persistent parametric model of one import
//! (decisions `2026-12-06-native-edit-history.md` A, amended by
//! `2026-12-07-native-history-storage.md`, D-S3.1 to D-S3.3).
//!
//! - **Identity:** a stable UUID assigned by the host adapter.
//! - **Base feature:** the section definition (`SectionHistory` with its
//!   recipe and vertical-edge steps, no cap treatment), built once by the
//!   ring planner, and again only when the section itself changes.
//! - **Native edits:** a `NativeHistory` of cap edits on the successive
//!   native states, with the engine of each state (native parent edit, or a
//!   reported section rebuild after a proven fold, D-S3.2).
//! - **Materialized state:** the current `NurbsBody`, stored with the
//!   definition in one immutable revision (`native_feature_v1`), its SHA-256
//!   digest and the certificate context. It is a certified cache of the
//!   state the definition defines, not a second definition: on a context
//!   mismatch it is rebuilt from the definition and certified again.
//!
//! The revision is a sidecar document of the host's companion directory
//! (D3); the host document carries only a reference (`native_feature_ref_v1`:
//! UUID, revision digest, host feature id). Revisions are immutable and
//! addressed by their digest, so an older host state (undo) still finds its
//! revision.

use super::compiled_sweep::{CONTEXT, LOCAL};
use super::history::{PickResolver, SectionHistory, TreatmentStep};
use super::native_cap::NativeCapSelection;
use super::native_edit_json::{edit_from_json, edit_json};
use super::native_history::{
    BlindPocketRequest, NativeEdit, NativeHistory, NativeOperation, NativeRequest, Rebuilt, Source,
    ThroughCutRequest, TransverseProfileRequest,
};
use super::through_cut::PocketConstruction;
use crate::edge_ops::EdgeOperation;
use crate::json::{object, Json};
use crate::nurbs_body::NurbsBody;

mod continuation;
mod design_tree;
mod locked;
mod orthogonal;
use super::search::policy;
mod station;
mod wall_lineage;
use super::native_history::CrossingPolicy;
pub use design_tree::{DesignKind, DesignRow};
type Result<T> = std::result::Result<T, &'static str>;

/// Schema of a sidecar revision.
pub const FEATURE_SCHEMA: &str = "native_feature_v1";
/// Schema of the reference embedded in the host document.
pub const REFERENCE_SCHEMA: &str = "native_feature_ref_v1";
/// Schema of an identity claim (one per allocated UUID).
pub const IDENTITY_SCHEMA: &str = "native_feature_identity_v1";
const BLIND_POCKET_CONTEXT: &str = "blind-pocket-policy-v1:compact-then-regular";

fn validation_context(edits: &[NativeEdit], crossing_policy: CrossingPolicy) -> String {
    let mut base = super::jacobian3::context();
    if edits
        .iter()
        .any(|e| matches!(e.operation, NativeOperation::TransverseProfile { .. }))
    {
        base.push_str(if crossing_policy == CrossingPolicy::Layered {
            ";transverse-profile-repartition-v1"
        } else if crossing_policy == CrossingPolicy::Balanced {
            ";transverse-profile-balanced-v5"
        } else if crossing_policy == CrossingPolicy::Tangent {
            ";transverse-profile-tangent-v4"
        } else if crossing_policy == CrossingPolicy::Local {
            ";transverse-profile-local-perimeter-v3"
        } else {
            ";transverse-profile-local-intervals-v2"
        });
    }
    if edits
        .iter()
        .any(|edit| matches!(edit.operation, NativeOperation::BlindPocket { .. }))
    {
        format!("{base};{BLIND_POCKET_CONTEXT}")
    } else {
        base
    }
}

/// What a through cut request did.
#[derive(Clone, Debug, PartialEq)]
pub struct CutReport {
    /// Index of the edit in the native history.
    pub index: usize,
    pub edit: NativeEdit,
}

/// A blind-pocket transaction report. Construction mode is transient
/// diagnostics and is deliberately absent from the persisted edit.
#[derive(Clone, Debug, PartialEq)]
pub struct BlindPocketReport {
    pub index: usize,
    pub edit: NativeEdit,
    pub construction: PocketConstruction,
    pub entry_region: String,
    pub target_parent: String,
}

/// What a cap request did.
#[derive(Clone, Debug, PartialEq)]
pub struct CapReport {
    /// `added` or `replaced`.
    pub treatment: &'static str,
    /// Index of the edit in the native history.
    pub index: usize,
    pub edit: NativeEdit,
}

#[derive(Clone, Debug)]
pub struct NativeFeature {
    uuid: String,
    section: SectionHistory,
    history: NativeHistory,
}

/// The design feature of a recipe contour's walls (the naming of the native
/// builder).
pub(crate) fn wall_feature(recipe: &Json, contour: &str) -> Result<String> {
    if recipe.field("outer")?.field("id")?.text()? == contour {
        return Ok(format!("outer/{contour}"));
    }
    let known = recipe
        .field("operations")?
        .items()?
        .iter()
        .any(|op| op.field("id").and_then(Json::text) == Ok(contour));
    if !known {
        return Err("native_feature_unknown_contour");
    }
    Ok(format!("feature/{contour}/wall"))
}

/// The recipe contour of a wall design feature.
pub(super) fn contour_of(feature: &str) -> Result<&str> {
    feature
        .strip_prefix("outer/")
        .or_else(|| {
            feature
                .strip_prefix("feature/")
                .and_then(|f| f.strip_suffix("/wall"))
        })
        .ok_or("native_feature_unknown_wall_feature")
}

/// The section path as the source of a native history: base body and the
/// reported rebuild of a cap request list (S2, plan variants).
struct SectionSource<'a>(&'a SectionHistory);

impl Source for SectionSource<'_> {
    fn section_definition(&self) -> Option<&SectionHistory> {
        Some(self.0)
    }
    fn base(&self) -> Result<NurbsBody> {
        self.0.body()
    }

    fn rebuild(&self, requests: &[NativeRequest]) -> Result<Rebuilt> {
        if requests
            .iter()
            .any(|r| matches!(r, NativeOperation::TransverseProfile { .. }))
        {
            return Err("transverse_profile_section_rebuild_unsupported");
        }
        if requests
            .iter()
            .any(|request| matches!(request, NativeOperation::BlindPocket { .. }))
        {
            return Err("blind_pocket_section_rebuild_unsupported");
        }
        // Cap treatments in request order; through cuts become recipe holes,
        // each proven independent of the treatments before it (D10).
        let (recipe, caps) =
            super::cut_rebuild::section_inputs(&self.0.recipe()?, requests, |feature| {
                contour_of(feature).map(str::to_owned)
            })?;
        let r = super::native_body_capped_reported(&recipe, &caps)?;
        Ok(Rebuilt {
            body: r.body,
            variant: r.variant,
            on_base_plan: r.on_base_plan,
        })
    }
}

fn digest(body: &NurbsBody) -> String {
    crate::digest::sha256_hex(body.to_json().to_string().as_bytes())
}

impl NativeFeature {
    /// A new feature from a section recipe (one planner build).
    pub fn new(uuid: String, recipe: Json) -> Result<Self> {
        let section = SectionHistory::new(recipe)?;
        let history = NativeHistory::new(section.body()?)?;
        Ok(Self {
            uuid,
            section,
            history,
        })
    }

    /// Explicit straight-sweep construction. No solver job, fallback or ring plan.
    pub fn compile_sweep(uuid: String, recipe: Json) -> Result<Self> {
        Self::from_sweep(uuid, SectionHistory::compile(recipe)?)
    }

    fn from_sweep(uuid: String, section: SectionHistory) -> Result<Self> {
        if uuid.trim().is_empty() {
            return Err("empty compiled feature identity");
        }
        let compiled = section.sweep.as_ref().ok_or("not a compiled sweep")?;
        let history = NativeHistory::shared(compiled.body.clone())?;
        Ok(Self {
            uuid,
            section,
            history,
        })
    }

    /// Insert one top cut without replanning the stock or its collar.
    pub fn insert_sweep_cavity(&mut self, cut: Json) -> Result<()> {
        *self = Self::from_sweep(self.uuid.clone(), self.section.with_cavity(cut)?)?;
        Ok(())
    }

    /// Remove the named local cut only after clearing its dependents.
    pub fn remove_sweep_cavity(&mut self, contour: &str) -> Result<()> {
        if !self
            .section
            .sweep
            .as_ref()
            .is_some_and(|s| s.local && s.cap.is_none())
        {
            return Err("need an untreated local cavity");
        }
        let base = self.section.base_recipe();
        if base.field("operations")?.items()?[0].field("id")?.text()? != contour {
            return Err("unknown local cut");
        }
        let Json::Object(mut fields) = base.clone() else {
            return Err("invalid cavity stock");
        };
        fields.insert("operations".into(), Json::Array(vec![]));
        *self = Self::compile_sweep(self.uuid.clone(), Json::Object(fields))?;
        Ok(())
    }

    /// Publish a replacement only after complete certification. No prefix edits.
    pub fn recompile_sweep(&mut self, recipe: Json) -> Result<()> {
        let compiled = self.section.sweep.as_ref().ok_or("not a compiled sweep")?;
        if compiled.local {
            let before = self.section.base_recipe();
            for k in ["base_operation_id", "outer", "height_mm"] {
                if before.field(k)? != recipe.field(k)? {
                    return Err("local edit changed protected stock");
                }
            }
            let [op] = recipe.field("operations")?.items()? else {
                return Err("one removal required");
            };
            let old = &before.field("operations")?.items()?[0];
            for k in ["id", "operation_id"] {
                if old.field(k)? != op.field(k)? {
                    return Err("local edit changed cut identity");
                }
            }
        }
        let next = SectionHistory::rebuild_sweep(recipe, compiled.local)?;
        let cap = self.section.caps().first();
        let replacement = Self::from_sweep(self.uuid.clone(), next.replace_rim(cap)?)?;
        if (compiled.local || cap.is_some())
            && wall_lineage::sweep_sources(self.body())?
                != wall_lineage::sweep_sources(replacement.body())?
        {
            return Err("replaced sweep wall identity");
        }
        *self = replacement;
        Ok(())
    }

    /// Treat the complete top opening; replace or remove the same operation.
    pub fn set_sweep_rim(&mut self, contour: &str, op: Option<EdgeOperation>) -> Result<()> {
        if self
            .section
            .caps()
            .first()
            .is_some_and(|c| c.contour != contour)
            || (op.is_none() && self.section.caps().is_empty())
        {
            return Err("unknown compiled rim");
        }
        let cap = op.map(|operation| super::CapTreatment {
            contour: contour.into(),
            upper: true,
            operation,
        });
        *self = Self::from_sweep(self.uuid.clone(), self.section.replace_rim(cap.as_ref())?)?;
        Ok(())
    }

    /// In parent order, without the product assumptions of `sweep_view`.
    pub fn rim_spans(
        &self,
        budget: usize,
    ) -> Option<Result<Vec<Vec<crate::analysis_annulus::Element>>>> {
        let compiled = self.section.sweep.as_ref()?;
        if !compiled.local {
            compiled.cap.as_ref()?;
        }
        Some(
            compiled
                .spans(budget)
                .map(|cs| cs.into_iter().map(|c| c.elements).collect()),
        )
    }

    /// None denotes a non-product constructor, not a failed extraction.
    pub fn sweep_view(&self, budget: usize) -> Option<Result<crate::analysis_recipe::View>> {
        self.section.sweep.as_ref().map(|s| s.view(budget))
    }

    fn edit_state(&self) -> Result<NativeHistory> {
        if self.is_locked_section() {
            return Err("replace the complete locked section");
        }
        if self.station_report().is_some() {
            return Err("replace the complete station definition");
        }
        if self.section.crossing {
            return Err("unsupported orthogonal crossing edit");
        }
        if self.section.sweep.is_some() {
            return Err("replace the complete sweep definition");
        }
        Ok(self.history.clone())
    }

    pub fn uuid(&self) -> &str {
        &self.uuid
    }

    /// A copy under another identity (controlled duplication of a host
    /// feature: the two never share a mutable identity).
    pub fn duplicate(&self, uuid: String) -> Self {
        Self {
            uuid,
            ..self.clone()
        }
    }

    /// Rebuild the design and prove strict orientation on each closed Bézier span.
    /// This analysis admission preserves the persistent parent parameterizations.
    pub fn regular_analysis_parents(&self) -> Result<NurbsBody> {
        let rebuilt = self.replayed_analysis_parents()?;
        for parent in &rebuilt.parents {
            for cell in parent
                .extract_bezier()
                .map_err(|_| "native analysis span extraction failed")?
            {
                use super::jacobian3::{verdict, Verdict};
                match verdict(cell.block.degrees, &cell.block.controls, &[]) {
                    Verdict::Certified => {}
                    Verdict::Negative(_) => return Err("negative native analysis span Jacobian"),
                    Verdict::Inconclusive => {
                        return Err(
                            "native analysis span lacks a strict positive Jacobian certificate",
                        )
                    }
                }
            }
        }
        Ok(rebuilt)
    }

    /// Reproduce the stored geometry exactly before field-specific mechanical admission.
    pub(crate) fn replayed_analysis_parents(&self) -> Result<NurbsBody> {
        if self.is_locked_section() {
            return Err("locked section analysis is deferred");
        }
        if self.station_report().is_some() {
            return Err("station analysis is deferred");
        }
        let rebuilt = self.definition_body()?;
        if rebuilt.to_json() != self.body().to_json() {
            return Err("native mechanical definition does not reproduce the stored body");
        }
        rebuilt.validate_structure()?;
        Ok(rebuilt)
    }

    /// The current native body.
    pub fn body(&self) -> &NurbsBody {
        self.history.body()
    }

    pub fn edits(&self) -> &[NativeEdit] {
        self.history.edits()
    }

    pub fn section(&self) -> &SectionHistory {
        &self.section
    }

    /// The cap edit of a contour and cap side, if any.
    pub fn cap_index(&self, contour: &str, upper: bool) -> Option<usize> {
        self.edits().iter().position(|e| {
            e.cap().is_some_and(|(s, _)| {
                contour_of(&s.wall_feature) == Ok(contour) && s.upper == upper
            })
        })
    }

    /// The through cut that created a contour, if any.
    pub fn cut_index(&self, contour: &str) -> Option<usize> {
        self.edits()
            .iter()
            .position(|e| e.operation.cut().is_some_and(|r| r.cut.contour == contour))
    }

    /// The blind pocket that created a contour, if any.
    pub fn blind_pocket_index(&self, contour: &str) -> Option<usize> {
        self.edits().iter().position(|edit| {
            edit.operation
                .blind_pocket()
                .is_some_and(|request| request.pocket.contour == contour)
        })
    }

    pub fn transverse_profile(&self, contour: &str) -> Option<(usize, &TransverseProfileRequest)> {
        self.edits()
            .iter()
            .enumerate()
            .find_map(|(i, e)| match &e.operation {
                NativeOperation::TransverseProfile { request } if request.contour == contour => {
                    Some((i, request))
                }
                _ => None,
            })
    }

    /// Append the requested removal or replace the same attached sketch and replay its suffix.
    pub fn set_transverse_profile(
        &mut self,
        request: TransverseProfileRequest,
    ) -> Result<CutReport> {
        self.set_crossing(request, CrossingPolicy::Compact)
    }

    /// Keep a straight exterior band around a treated crossed pocket.
    pub fn set_local_transverse_profile(
        &mut self,
        request: TransverseProfileRequest,
    ) -> Result<CutReport> {
        self.set_crossing(request, CrossingPolicy::Tangent)
    }

    /// Rebuild the crossing with a quadratic sweep coordinate at isolated turns.
    pub fn set_balanced_transverse_profile(
        &mut self,
        request: TransverseProfileRequest,
    ) -> Result<CutReport> {
        self.set_crossing(request, CrossingPolicy::Balanced)
    }

    fn set_crossing(
        &mut self,
        request: TransverseProfileRequest,
        policy: CrossingPolicy,
    ) -> Result<CutReport> {
        if self.cut_index(&request.contour).is_some()
            || self.blind_pocket_index(&request.contour).is_some()
            || wall_feature(&self.section.recipe()?, &request.contour).is_ok()
        {
            return Err("native_feature_duplicate_contour");
        }
        let existing = self.transverse_profile(&request.contour);
        if existing.is_some_and(|(_, r)| {
            r.host_entry_face != request.host_entry_face
                || r.sketch_feature != request.sketch_feature
                || r.entry_face_identity != request.entry_face_identity
        }) {
            return Err("transverse_profile_attachment_mismatch");
        }
        let mut next = self.edit_state()?;
        let source = SectionSource(&self.section);
        // A replacement of the first crossing creates a fresh revision. Earlier
        // saved crossings retain their construction context on read and audit.
        let prefix = existing.map_or(next.edits().len(), |(index, _)| index);
        if !next.edits()[..prefix]
            .iter()
            .any(|e| matches!(e.operation, NativeOperation::TransverseProfile { .. }))
        {
            next.crossing_policy = policy;
        }
        let operation = NativeOperation::TransverseProfile { request };
        let index = if let Some((index, _)) = existing {
            next.replace_operation(index, operation, Some(&source))?;
            index
        } else {
            next.push_operation(operation, Some(&source))?;
            next.edits().len() - 1
        };
        let edit = next.edits()[index].clone();
        self.history = next;
        Ok(CutReport { index, edit })
    }

    /// The design feature of a contour's walls: a recipe contour, or a hole
    /// created by a through cut.
    fn wall_feature_of(&self, contour: &str) -> Result<String> {
        if self.transverse_profile(contour).is_some()
            || self.cut_index(contour).is_some()
            || self.blind_pocket_index(contour).is_some()
        {
            return Ok(format!("feature/{contour}/wall"));
        }
        wall_feature(&self.section.recipe()?, contour)
    }

    /// A local through cut (a new typed edit at the end of the history),
    /// all or nothing. A contour id already used by the recipe or by
    /// another cut is refused.
    pub fn through_cut(&mut self, request: ThroughCutRequest) -> Result<CutReport> {
        let contour = request.cut.contour.as_str();
        if self.cut_index(contour).is_some()
            || self.transverse_profile(contour).is_some()
            || self.blind_pocket_index(contour).is_some()
            || wall_feature(&self.section.recipe()?, contour).is_ok()
        {
            return Err("native_feature_duplicate_contour");
        }
        let source = SectionSource(&self.section);
        let mut next = self.edit_state()?;
        next.push_operation(NativeOperation::ThroughCut { request }, Some(&source))?;
        let index = next.edits().len() - 1;
        let edit = next.edits()[index].clone();
        self.history = next;
        Ok(CutReport { index, edit })
    }

    /// Add a native circular blind pocket transactionally. The kernel resolves
    /// and normalizes its semantic entry region and target parent before the
    /// operation is committed.
    pub fn blind_pocket(&mut self, request: BlindPocketRequest) -> Result<BlindPocketReport> {
        let contour = request.pocket.contour.as_str();
        if self.cut_index(contour).is_some()
            || self.transverse_profile(contour).is_some()
            || self.blind_pocket_index(contour).is_some()
            || wall_feature(&self.section.recipe()?, contour).is_ok()
        {
            return Err("native_feature_duplicate_contour");
        }
        let source = SectionSource(&self.section);
        let mut next = self.edit_state()?;
        let construction = next
            .push_operation_report(NativeOperation::BlindPocket { request }, Some(&source))?
            .ok_or("blind_pocket_construction_diagnostic_missing")?;
        let index = next.edits().len() - 1;
        let edit = next.edits()[index].clone();
        let normalized = edit
            .operation
            .blind_pocket()
            .ok_or("blind_pocket_normalized_request_missing")?;
        let entry_region = normalized
            .entry_region
            .clone()
            .ok_or("blind_pocket_entry_region_not_normalized")?;
        let target_parent = normalized
            .target_parent_hint
            .clone()
            .ok_or("blind_pocket_parent_not_normalized")?;
        self.history = next;
        Ok(BlindPocketReport {
            index,
            edit,
            construction,
            entry_region,
            target_parent,
        })
    }

    /// Replace a pocket definition and replay every later edit atomically.
    pub fn replace_blind_pocket(
        &mut self,
        contour: &str,
        request: BlindPocketRequest,
    ) -> Result<BlindPocketReport> {
        if request.pocket.contour != contour {
            return Err("native_feature_blind_pocket_contour_mismatch");
        }
        let index = self
            .blind_pocket_index(contour)
            .ok_or("native_feature_unknown_blind_pocket")?;
        if self.edits().iter().enumerate().any(|(i, edit)| {
            i != index
                && (edit
                    .operation
                    .cut()
                    .is_some_and(|cut| cut.cut.contour == contour)
                    || edit
                        .operation
                        .blind_pocket()
                        .is_some_and(|pocket| pocket.pocket.contour == contour))
        }) {
            return Err("native_feature_duplicate_contour");
        }
        let source = SectionSource(&self.section);
        let mut next = self.edit_state()?;
        let construction = next
            .replace_operation_report(
                index,
                NativeOperation::BlindPocket { request },
                Some(&source),
            )?
            .ok_or("blind_pocket_construction_diagnostic_missing")?;
        let edit = next.edits()[index].clone();
        let normalized = edit
            .operation
            .blind_pocket()
            .ok_or("blind_pocket_normalized_request_missing")?;
        let entry_region = normalized
            .entry_region
            .clone()
            .ok_or("blind_pocket_entry_region_not_normalized")?;
        let target_parent = normalized
            .target_parent_hint
            .clone()
            .ok_or("blind_pocket_parent_not_normalized")?;
        self.history = next;
        Ok(BlindPocketReport {
            index,
            edit,
            construction,
            entry_region,
            target_parent,
        })
    }

    /// Return the semantic cap-face identity for a host face ordinal. The
    /// ordinal is resolved against the current split-edge face map and is
    /// never persisted as a design identity.
    pub fn entry_face_identity_for_host_ordinal(&self, ordinal: usize) -> Result<String> {
        super::native_history::design_face_identity(self.host_region(ordinal)?)
    }

    pub fn lateral_entry_for_host_ordinal(&self, ordinal: usize) -> Result<String> {
        super::native_history::lateral_identity(self.host_region(ordinal)?)
    }

    fn host_region(&self, ordinal: usize) -> Result<&crate::nurbs_body::DesignBoundaryRegion> {
        let body = self.body();
        let faces = body
            .split_edge_face_regions()
            .map_err(|_| "blind_pocket_host_face_map_invalid")?;
        let region_index = *faces
            .get(ordinal)
            .ok_or("blind_pocket_host_face_ordinal_unknown")?;
        body.boundary_regions
            .get(region_index)
            .ok_or("blind_pocket_host_face_region_unknown")
    }

    /// Treat a whole cap contour: a new native edit, or the replacement of
    /// the existing edit of this contour and cap (later edits replayed).
    /// All or nothing.
    pub fn cap_edit(
        &mut self,
        contour: &str,
        upper: bool,
        operation: EdgeOperation,
    ) -> Result<CapReport> {
        self.cap_edit_entities(contour, upper, operation, vec![])
    }

    pub fn passage_round(
        &mut self,
        key: [String; 3],
        operation: EdgeOperation,
    ) -> Result<CapReport> {
        let mut next = self.edit_state()?;
        let index = self.edits().len();
        next.push_operation(
            NativeOperation::PassageRound { key, operation },
            Some(&SectionSource(&self.section)),
        )?;
        let edit = next.edits()[index].clone();
        self.history = next;
        Ok(CapReport {
            index,
            edit,
            treatment: "added",
        })
    }
    /// One longitudinal edge, optionally with its two incident cap rails.
    pub fn stock_junction(
        &mut self,
        contour: &str,
        mut entities: Vec<String>,
        cap: Option<bool>,
        operation: EdgeOperation,
    ) -> Result<CapReport> {
        entities.sort();
        let selection = NativeCapSelection {
            wall_feature: self.wall_feature_of(contour)?,
            upper: cap.unwrap_or(true),
        };
        let request = NativeOperation::StockJunction {
            selection,
            entities,
            operation,
            with_cap: cap.is_some(),
        };
        let mut next = self.edit_state()?;
        let index = self.edits().len();
        next.push_operation(request, Some(&SectionSource(&self.section)))?;
        let edit = next.edits()[index].clone();
        self.history = next;
        Ok(CapReport {
            index,
            edit,
            treatment: "added",
        })
    }

    /// Set the complete selection for this treatment. Empty means the full contour.
    pub fn cap_edit_entities(
        &mut self,
        contour: &str,
        upper: bool,
        operation: EdgeOperation,
        mut entities: Vec<String>,
    ) -> Result<CapReport> {
        let source = SectionSource(&self.section);
        let mut next = self.edit_state()?;
        entities.sort();
        entities.dedup();
        let request = NativeOperation::CapTreatment {
            selection: NativeCapSelection {
                wall_feature: self.wall_feature_of(contour)?,
                upper,
            },
            operation,
            entities,
        };
        let (treatment, index) = match self.cap_index(contour, upper) {
            Some(k) => {
                next.replace_operation(k, request, Some(&source))?;
                ("replaced", k)
            }
            None => {
                next.push_operation(request, Some(&source))?;
                ("added", next.edits().len() - 1)
            }
        };
        let edit = next.edits()[index].clone();
        self.history = next;
        Ok(CapReport {
            treatment,
            index,
            edit,
        })
    }

    /// Remove the cap edit of a contour and cap (later edits replayed).
    pub fn remove_cap(&mut self, contour: &str, upper: bool) -> Result<()> {
        let k = self
            .cap_index(contour, upper)
            .ok_or("native_feature_unknown_cap_edit")?;
        let source = SectionSource(&self.section);
        let mut next = self.edit_state()?;
        next.remove_with(k, Some(&source))?;
        self.history = next;
        Ok(())
    }

    /// Replan the stock section with an authored NURBS removal over the
    /// requested axial interval. A replacement replays the native suffix.
    /// New removals cannot move ahead of earlier edits in history.
    pub fn set_profile_cut(
        &mut self,
        contour: &str,
        spans: &[Vec<[f64; 3]>],
        entity_ids: &[String],
        depth_mm: f64,
        upper: bool,
    ) -> Result<()> {
        let recipe = self.section.recipe()?;
        let existing = recipe
            .field("operations")?
            .items()?
            .iter()
            .any(|op| op.field("id").and_then(Json::text) == Ok(contour));
        if !existing
            && (!self.edits().is_empty()
                || !self.section.steps().is_empty()
                || !self.section.caps().is_empty())
        {
            return Err("profile_cut_after_native_treatment_unsupported");
        }
        let operation = super::sketch_input::profile_cut_operation(
            spans,
            entity_ids,
            contour,
            self.section.height_mm()?,
            depth_mm,
            upper,
        )?;
        self.section_change(|s| s.set_profile_cut(contour, operation))
    }

    /// A section change (vertical-edge step added or replaced): the base is
    /// rebuilt by the planner and every native edit replayed on it.
    fn section_change(
        &mut self,
        change: impl FnOnce(&mut SectionHistory) -> Result<()>,
    ) -> Result<()> {
        let mut history = self.edit_state()?;
        let mut section = self.section.clone();
        change(&mut section)?;
        history.rebase(section.body()?, Some(&SectionSource(&section)))?;
        self.section = section;
        self.history = history;
        Ok(())
    }

    pub fn push_step(&mut self, step: TreatmentStep) -> Result<()> {
        self.section_change(|s| s.push(step))
    }

    pub fn replace_step(&mut self, index: usize, operation: EdgeOperation) -> Result<()> {
        self.section_change(|s| s.replace(index, operation))
    }

    /// Pick resolution on the current native state: the recipe contours,
    /// through-cut holes and blind-pocket walls.
    pub fn pick_resolver(&self) -> Result<PickResolver> {
        self.complete_picker(self.section.resolver_for(self.body())?)
    }

    /// The host checks the serialized operand and resolves face ordinals
    /// on the very same presentation, before any changes to the body.
    pub fn step_and_pick_resolver(&self) -> std::result::Result<(String, PickResolver), String> {
        let body = self.body();
        let (shell, planes, regions) = body.split_edge_presentation()?;
        let picker =
            self.complete_picker(self.section.resolver_from_faces(body, &planes, regions)?)?;
        Ok((body.write_split_edge_presentation(shell, planes)?, picker))
    }

    fn complete_picker(&self, mut resolver: PickResolver) -> Result<PickResolver> {
        for e in self.edits() {
            if let Some(r) = e.operation.cut() {
                resolver.add_closed_contour(&r.cut.contour, &[r.cut.entity.clone()]);
            }
            if let Some(r) = e.operation.blind_pocket() {
                resolver.add_closed_contour(&r.pocket.contour, &[r.pocket.entity.clone()]);
                let floor_upper = r.pocket.entry == super::PocketEntry::Lower;
                let treatment = self
                    .cap_index(&r.pocket.contour, floor_upper)
                    .and_then(|i| self.edits()[i].cap())
                    .map(|(_, operation)| operation);
                resolver.register_pocket_floor(self.body(), r, treatment)?;
            }
        }
        Ok(resolver)
    }

    /// The sidecar revision: definition, materialized state, digests.
    pub fn to_json(&self) -> Json {
        let edits = self.edits().iter().map(edit_json).collect();
        object([
            ("schema", Json::String(FEATURE_SCHEMA.into())),
            ("uuid", Json::String(self.uuid.clone())),
            ("section", self.section.to_json()),
            ("edits", Json::Array(edits)),
            ("body", self.body().to_json()),
            ("body_digest", Json::String(digest(self.body()))),
            (
                "context",
                Json::String(if self.is_locked_section() {
                    policy::CONTEXT.into()
                } else if self.station_report().is_some() {
                    station::CONTEXT.into()
                } else if self.section.crossing {
                    orthogonal::CONTEXT.into()
                } else if let Some(s) = &self.section.sweep {
                    s.context().into()
                } else {
                    validation_context(self.edits(), self.history.crossing_policy)
                }),
            ),
        ])
    }

    /// The revision's text and its content digest (its sidecar address).
    pub fn revision(&self) -> (String, String) {
        let text = self.to_json().to_string();
        let digest = crate::digest::sha256_hex(text.as_bytes());
        (text, digest)
    }

    /// Read a revision back. The stored state is reused when its digest and
    /// the certificate context match and it carries every recorded edit;
    /// when only the context differs it is rebuilt from the definition and
    /// certified again; any other inconsistency is refused (no guessed
    /// geometry).
    pub fn from_json(value: &Json) -> Result<Self> {
        value.keys(&[
            "schema",
            "uuid",
            "section",
            "edits",
            "body",
            "body_digest",
            "context",
        ])?;
        if value.field("schema")?.text()? != FEATURE_SCHEMA {
            return Err("native_feature_unknown_schema");
        }
        // An unknown policy version must not enter the legacy replan path.
        let replay = value.field("section")?.field("replay")?;
        if value
            .field("context")?
            .text()?
            .starts_with("polygonal-section:")
            || replay
                .field("context")
                .and_then(Json::text)
                .is_ok_and(|s| s.starts_with("polygonal-section:"))
            || replay.field("charts").is_ok()
        {
            return Self::read_locked(value);
        }
        if value.field("context")?.text()? == station::CONTEXT
            || value
                .field("section")?
                .field("base")?
                .field("schema")
                .and_then(Json::text)
                == Ok(crate::stations::recipe::SCHEMA)
        {
            return Self::read_station(value);
        }
        // A compiled crossing has no independently replayable section.
        // A changed context must not send it to the incremental planner.
        if value.field("context")?.text()? == orthogonal::CONTEXT
            || (value.field("section")?.field("replay")? == &Json::Null
                && value.field("edits")?.items()?.first().is_some_and(|e| {
                    e.field("kind").and_then(Json::text) == Ok("transverse_profile_cut")
                }))
        {
            return Self::read_crossing(value);
        }
        let section = SectionHistory::parse(value.field("section")?)?;
        if section.sweep.is_some() || matches!(value.field("context")?.text()?, CONTEXT | LOCAL) {
            // Recompute the certificate once at the trust boundary. Equality
            // includes every parent, interface, face, edit, context and digest.
            let feature = Self::from_sweep(value.field("uuid")?.text()?.into(), section)?;
            if &feature.to_json() != value {
                return Err("compiled sweep revision mismatch");
            }
            return Ok(feature);
        }
        if !section.caps().is_empty() {
            return Err("native_feature_section_has_caps");
        }
        let edits = value
            .field("edits")?
            .items()?
            .iter()
            .map(edit_from_json)
            .collect::<Result<Vec<_>>>()?;
        let body = NurbsBody::from_json(value.field("body")?)
            .map_err(|_| "native_feature_body_unreadable")?;
        if digest(&body) != value.field("body_digest")?.text()? {
            return Err("native_feature_body_digest_mismatch");
        }
        let uuid = value.field("uuid")?.text()?.to_owned();
        let stored_context = value.field("context")?.text()?;
        let Some(crossing_policy) = [
            CrossingPolicy::Compact,
            CrossingPolicy::Layered,
            CrossingPolicy::Local,
            CrossingPolicy::Tangent,
            CrossingPolicy::Balanced,
        ]
        .into_iter()
        .find(|mode| stored_context == validation_context(&edits, *mode)) else {
            let history = replayed(&section, &edits, CrossingPolicy::Compact)?;
            return Ok(Self {
                uuid,
                section,
                history,
            });
        };
        // A matching body digest only authenticates the stored geometry.
        // Old revisions can contain a partial cut that escaped the stock.
        super::section_input(&section.recipe()?)?;
        check_edits_present(&body, &edits)?;
        let mut history = NativeHistory::restore(edits, body)?;
        history.crossing_policy = crossing_policy;
        Ok(Self {
            uuid,
            section,
            history,
        })
    }
}

impl NativeFeature {
    /// The body the definition defines, rebuilt from scratch (planner base,
    /// then every native edit with the same fallback rules), for audits of
    /// the stored state.
    pub fn definition_body(&self) -> Result<NurbsBody> {
        if self.is_locked_section() {
            return self
                .locked_token()?
                .replay(self.section.base_recipe())
                .map(|v| v.body)
                .map_err(|_| "locked section replay failed");
        }
        if self.station_report().is_some() {
            return crate::stations::recipe::compile(self.section.base_recipe())
                .map(|(body, _)| body)
                .map_err(|_| "station definition did not recompile");
        }
        if self.section.crossing {
            return super::orthogonal_crossing::compile(
                self.section.base_recipe(),
                self.lateral_request()?,
            );
        }
        if let Some(compiled) = &self.section.sweep {
            return SectionHistory::rebuild_sweep(
                self.section.base_recipe().clone(),
                compiled.local,
            )?
            .replace_rim(self.section.caps().first())?
            .body();
        }
        Ok(
            replayed(&self.section, self.edits(), self.history.crossing_policy)?
                .body()
                .clone(),
        )
    }
}

/// The history of `edits` replayed on the planner base of `section`.
fn replayed(
    section: &SectionHistory,
    edits: &[NativeEdit],
    crossing_policy: CrossingPolicy,
) -> Result<NativeHistory> {
    let mut history = NativeHistory::new(section.body()?)?;
    history.crossing_policy = crossing_policy;
    let source = SectionSource(section);
    for e in edits {
        history.push_operation(e.operation.clone(), Some(&source))?;
    }
    Ok(history)
}

/// Every recorded edit has its regions on the stored body: the treatment
/// surface of a cap edit, the wall of a cut's hole.
fn check_edits_present(body: &NurbsBody, edits: &[NativeEdit]) -> Result<()> {
    for e in edits {
        let present = match &e.operation {
            NativeOperation::PassageRound { key, .. } => body
                .parent(&format!("{}/inside-round/{}", key[1], key[2]))
                .is_ok(),
            NativeOperation::StockJunction {
                selection,
                entities,
                operation,
                ..
            } => {
                let role = if matches!(operation, EdgeOperation::Fillet { .. }) {
                    "stock_corner_fillet"
                } else {
                    "stock_corner_chamfer"
                };
                entities.iter().all(|id| {
                    body.boundary_regions.iter().any(|r| {
                        r.feature == selection.wall_feature
                            && r.lineage.field("role").and_then(Json::text) == Ok(role)
                            && r.lineage.field("sketch_entity_id").and_then(Json::text)
                                == Ok(id.as_str())
                    })
                })
            }

            NativeOperation::CapTreatment {
                entities,
                selection,
                operation,
            } => {
                let role = match operation {
                    EdgeOperation::Fillet { .. } => "cap_fillet",
                    EdgeOperation::Chamfer { .. } => "cap_chamfer",
                };
                let cap = if selection.upper { "end" } else { "start" };
                let faces = body.boundary_regions.iter().filter(|r| {
                    r.feature == selection.wall_feature
                        && r.lineage.field("role").and_then(Json::text) == Ok(role)
                        && r.metadata
                            .field("contact_rails")
                            .and_then(|c| c.field("cap"))
                            .and_then(Json::text)
                            == Ok(cap)
                });
                if entities.is_empty() {
                    faces.count() > 0
                } else {
                    let actual = faces
                        .map(|r| r.lineage.field("sketch_entity_id")?.text())
                        .collect::<Result<std::collections::BTreeSet<_>>>()?;
                    let mut expected = std::collections::BTreeSet::new();
                    for entry in edits {
                        if let NativeOperation::CapTreatment {
                            selection: s,
                            operation: op,
                            entities: ids,
                        } = &entry.operation
                        {
                            if s == selection
                                && std::mem::discriminant(op) == std::mem::discriminant(operation)
                            {
                                for id in ids {
                                    if !expected.insert(id.as_str()) {
                                        return Err("duplicate_cap_entity");
                                    }
                                }
                            }
                        }
                    }
                    super::native_history::selective_wall(body, &selection.wall_feature)
                        && actual == expected
                }
            }
            NativeOperation::TransverseProfile { request } => {
                let wall = format!("feature/{}/wall", request.contour);
                body.boundary_regions.iter().any(|r| r.feature == wall)
            }
            NativeOperation::ThroughCut { request } => {
                wall_lineage::check_cut(body, &request.cut).is_ok()
            }
            NativeOperation::BlindPocket { request } => {
                let wall = format!("feature/{}/wall", request.pocket.contour);
                let floor = format!("feature/{}/floor", request.pocket.contour);
                let same_source = |region: &&crate::nurbs_body::DesignBoundaryRegion| {
                    region.lineage.field("operation_id").and_then(Json::text)
                        == Ok(request.pocket.operation_id.as_str())
                        && region
                            .lineage
                            .field("sketch_entity_id")
                            .and_then(Json::text)
                            == Ok(request.pocket.entity.as_str())
                };
                let wall_present = body.boundary_regions.iter().filter(same_source).any(|r| {
                    r.feature == wall
                        && matches!(
                            r.lineage.field("role").and_then(Json::text),
                            Ok("blind_wall" | "cap_fillet" | "cap_chamfer")
                        )
                });
                let floor_present = body.boundary_regions.iter().filter(same_source).any(|r| {
                    r.feature == floor
                        && r.lineage.field("role").and_then(Json::text) == Ok("blind_floor")
                });
                let entry_present = request.entry_region.as_ref().is_some_and(|feature| {
                    body.boundary_regions.iter().any(|region| {
                        &region.feature == feature
                            && super::native_history::design_face_identity(region).as_deref()
                                == Ok(request.entry_face_identity.as_str())
                    })
                });
                wall_present && floor_present && entry_present
            }
        };
        if !present {
            return Err("native_feature_state_misses_an_edit");
        }
    }
    Ok(())
}

/// The reference embedded in the host document.
pub fn reference_json(uuid: &str, revision: &str, host_feature: Option<u64>) -> Json {
    object([
        ("schema", Json::String(REFERENCE_SCHEMA.into())),
        ("uuid", Json::String(uuid.into())),
        ("revision", Json::String(revision.into())),
        (
            "host_feature",
            host_feature.map_or(Json::Null, |id| Json::Number(id.to_string())),
        ),
    ])
}

/// A parsed reference: UUID, revision digest, bound host feature.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FeatureReference {
    pub uuid: String,
    pub revision: String,
    pub host_feature: Option<u64>,
}

pub fn is_reference(value: &Json) -> bool {
    value.field("schema").and_then(Json::text) == Ok(REFERENCE_SCHEMA)
}

fn safe_reference_token(s: &str) -> bool {
    !s.is_empty()
        && s.chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '-' || c == ':')
}

pub fn reference_from_json(value: &Json) -> Result<FeatureReference> {
    value.keys(&["schema", "uuid", "revision", "host_feature"])?;
    if !is_reference(value) {
        return Err("native_feature_unknown_reference");
    }
    let revision = value.field("revision")?.text()?.to_owned();
    let uuid = value.field("uuid")?.text()?.to_owned();
    if !safe_reference_token(&uuid)
        || !revision.starts_with("sha256:")
        || !safe_reference_token(&revision)
    {
        return Err("native_feature_invalid_reference");
    }
    Ok(FeatureReference {
        uuid,
        revision,
        host_feature: match value.field("host_feature")? {
            Json::Null => None,
            v => Some(v.number()?),
        },
    })
}

/// Sidecar path of a revision (immutable, content addressed). Flat at the
/// companion root: the host writes files only into existing folders and the
/// plugin cannot create one.
pub fn revision_path(uuid: &str, revision: &str) -> String {
    format!(
        "native-{uuid}-{}.json",
        revision.trim_start_matches("sha256:")
    )
}

/// Read a revision text after checking its digest against the reference.
pub fn verified_revision(text: &str, reference: &FeatureReference) -> Result<NativeFeature> {
    if crate::digest::sha256_hex(text.as_bytes()) != reference.revision {
        return Err("native_feature_revision_digest_mismatch");
    }
    let json = crate::json::parse(text).map_err(|_| "native_feature_revision_unreadable")?;
    let feature = NativeFeature::from_json(&json)?;
    if feature.uuid != reference.uuid {
        return Err("native_feature_uuid_mismatch");
    }
    Ok(feature)
}

/// Sidecar path of the identity claim of a UUID (written once, when the
/// UUID is allocated; flat, as `revision_path`).
pub fn identity_path(uuid: &str) -> String {
    format!("native-{uuid}-identity.json")
}

/// The identity claim written at `identity_path(uuid)`.
pub fn identity_json(uuid: &str) -> String {
    object([
        ("schema", Json::String(IDENTITY_SCHEMA.into())),
        ("uuid", Json::String(uuid.into())),
    ])
    .to_string()
}

/// The first UUID of the sequence derived from `seed` (`seed`, then
/// `seed|1`, `seed|2`, ...) whose identity claim is not already present
/// (`claimed(path)`). The host gives the plugin no entropy source, so
/// uniqueness holds among the features allocated in one companion
/// directory: two independent features with the same definition and the
/// same host timeline get different UUIDs. A copied document carries the
/// same reference (same lineage); its revisions stay content addressed.
pub fn allocate_uuid(seed: &[u8], mut claimed: impl FnMut(&str) -> bool) -> String {
    (0u64..)
        .map(|k| {
            let mut s = seed.to_vec();
            if k > 0 {
                s.extend_from_slice(format!("|{k}").as_bytes());
            }
            derived_uuid(&s)
        })
        .find(|uuid| !claimed(&identity_path(uuid)))
        .expect("an unbounded sequence has an unclaimed UUID")
}

/// A UUID (RFC 9562 version 8 layout) derived from a digest of `seed`.
pub fn derived_uuid(seed: &[u8]) -> String {
    let d = crate::digest::sha256(seed);
    let mut b = [0u8; 16];
    b.copy_from_slice(&d[..16]);
    b[6] = (b[6] & 0x0f) | 0x80;
    b[8] = (b[8] & 0x3f) | 0x80;
    let h: String = b.iter().map(|x| format!("{x:02x}")).collect();
    format!(
        "{}-{}-{}-{}-{}",
        &h[0..8],
        &h[8..12],
        &h[12..16],
        &h[16..20],
        &h[20..32]
    )
}
