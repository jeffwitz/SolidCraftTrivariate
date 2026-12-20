//! History of native operations on a base body (decision
//! `docs/decisions/2026-12-06-native-edit-history.md`, option A, amended by
//! `docs/decisions/2026-12-07-native-history-storage.md` and typed by
//! `docs/decisions/2026-12-07-typed-native-operations.md`): an ordered list
//! of typed operations (cap treatments by `edit_cap`, local through cuts by
//! `through_cut`), each applied to the native result of the previous one.
//!
//! Every edit records the engine that built its state, and separately the
//! change of partition: `NativeParentEdit` (the parents of the previous
//! state edited in place, partition unchanged), `NativeTopologyEdit` (a
//! local replacement of parents required by a topological change; the
//! deleted and created parents are recorded) or `SectionRebuild` (D-S3.2:
//! the cap edit folds or cannot be certified on the existing partition, and
//! a `Source` rebuilt the whole definition up to this edit on another plan
//! variant; reported, with its reason). Nothing else falls back: any other
//! refusal refuses the transaction.
//!
//! States are kept per prefix when known (`None` when the history was read
//! back from a stored current state); a missing state is rebuilt from the
//! base by replaying the recorded requests. Replacing or removing edit `k`
//! replays the later edits from the state before `k`; if one no longer
//! applies, the whole transaction is refused and the history is left
//! unchanged. Selections are semantic (the design feature of the walls and
//! the cap side), so the support of a replayed edit is re-derived.

use super::native_cap::{edit_cap, NativeCapEdit, NativeCapSelection};
use super::pocket_rim::edit_blind_pocket_opening_rim;
use super::through_cut::{
    blind_pocket, through_cut, BlindPocketEdit, CircularBlindPocket, PocketConstruction,
    PocketEntry, PocketFrame, ThroughCut,
};
use crate::edge_ops::EdgeOperation;
use crate::nurbs_body::NurbsBody;

type Result<T> = std::result::Result<T, &'static str>;

pub(super) fn design_face_identity(
    region: &crate::nurbs_body::DesignBoundaryRegion,
) -> Result<String> {
    let operation = region
        .lineage
        .field("operation_id")
        .and_then(crate::json::Json::text)
        .map_err(|_| "blind_pocket_entry_face_lineage_missing")?;
    let role = region
        .lineage
        .field("role")
        .and_then(crate::json::Json::text)
        .map_err(|_| "blind_pocket_entry_face_lineage_missing")?;
    if role != "cap_start" && role != "cap_end" {
        return Err("blind_pocket_entry_face_not_cap");
    }
    let entity = region
        .lineage
        .field("sketch_entity_id")
        .and_then(crate::json::Json::text)
        .ok();
    Ok(crate::edge_ops::request::design_face_name(
        operation, role, entity,
    ))
}

/// The persisted definition of a local through cut: its exact quantized
/// geometry and semantic identity (`cut`: centre and radius in the section
/// frame, contour, operation and entity ids of the new hole), the host
/// sketch it comes from (dependencies and provenance only), the cap plane it
/// is drawn on, cut into the material through the whole body. The parents it
/// creates or deletes are results, never inputs.
#[derive(Clone, Debug, PartialEq)]
pub struct ThroughCutRequest {
    pub cut: ThroughCut,
    /// Host sketch feature id.
    pub sketch_feature: String,
    /// Host sketch entity ids of the profile.
    pub entities: Vec<String>,
    /// The sketch plane is the upper cap (`end`) or the lower one (`start`).
    pub upper: bool,
}

/// A persistent blind-pocket definition. The target parent id is a semantic
/// hint, not an array index; replay resolves the unique input face region and
/// revalidates the exact frame against the current prefix state.
#[derive(Clone, Debug, PartialEq)]
pub struct BlindPocketRequest {
    pub pocket: CircularBlindPocket,
    pub frame: PocketFrame,
    pub sketch_feature: String,
    pub entities: Vec<String>,
    /// Persistent SolidCraft face anchor serialized by the host adapter. It is
    /// retained as provenance; the kernel validates its semantic identity
    /// separately and never interprets this string as geometry.
    pub host_entry_face: String,
    /// Canonical semantic face name derived from the persistent host face
    /// mapping (`operation_id`, role and sketch entity), never an ordinal.
    pub entry_face_identity: String,
    /// Native entry-region identity resolved by the kernel on first apply.
    /// Replay treats it as a preference and resolves the current region again
    /// from face lineage and entry side.
    pub entry_region: Option<String>,
    /// Parent id resolved by the kernel, never an ordinal and never trusted
    /// without revalidation during replay.
    pub target_parent_hint: Option<String>,
}

/// Exact sketch coordinates and the semantic attachment of a transverse removal.
#[derive(Clone, Debug, PartialEq)]
pub struct TransverseProfileRequest {
    pub contour: String,
    pub sketch_feature: String,
    pub host_entry_face: String,
    pub entry_face_identity: String,
    /// Outward normal; material is removed in the opposite direction.
    pub frame: PocketFrame,
    pub depth: crate::exact::bezier::Q,
    /// Native section contour with identified, quantized homogeneous controls.
    pub profile: crate::json::Json,
}

impl TransverseProfileRequest {
    /// Geometric cross-check after the two wall identities are resolved.
    pub fn on_entry_plane(&self, point: [f64; 3]) -> bool {
        use super::geometry::float;
        let Ok(t) = crate::tolerance::host_match(crate::tolerance::QUANTUM) else {
            return false;
        };
        let distance: f64 = (0..3)
            .map(|k| (point[k] - float(&self.frame.origin[k])) * float(&self.frame.normal[k]))
            .sum();
        distance.abs() <= t.numerator as f64 / t.denominator as f64
    }

    pub(super) fn validate(&self) -> Result<()> {
        if self.contour.is_empty()
            || self.sketch_feature.is_empty()
            || self.host_entry_face.is_empty()
            || self.entry_face_identity.is_empty()
            || self.profile.field("id")?.text()? != self.contour
            || self.depth <= crate::exact::bezier::Q::from_integer(0.into())
        {
            return Err("invalid_transverse_profile_request");
        }
        crate::curved_skeleton::validate_profile(&self.profile)?;
        super::through_cut::validate_pocket_frame(&self.frame)
    }
}

/// Semantic identity of one authored stock side. A selected region can be
/// one of several portions of the same original face.
pub(super) fn lateral_identity(region: &crate::nurbs_body::DesignBoundaryRegion) -> Result<String> {
    let source = &region.lineage;
    let role = source.field("role")?.text()?;
    if role != "lateral" || !region.feature.starts_with("outer/") {
        return Err("transverse_profile_requires_exterior_stock_wall");
    }
    let entity = source.field("sketch_entity_id")?.text()?;
    Ok(crate::edge_ops::request::design_face_name(
        source.field("operation_id")?.text()?,
        role,
        Some(entity),
    ))
}

/// A typed native operation (owner contract of 2026-12-07).
#[derive(Clone, Debug, PartialEq)]
pub enum NativeOperation {
    PassageRound {
        key: [String; 3],
        operation: EdgeOperation,
    },
    StockJunction {
        selection: NativeCapSelection,
        entities: Vec<String>,
        operation: EdgeOperation,
        with_cap: bool,
    },
    TransverseProfile {
        request: TransverseProfileRequest,
    },
    CapTreatment {
        /// Sorted sketch edges. Empty selects the entire contour.
        entities: Vec<String>,
        selection: NativeCapSelection,
        operation: EdgeOperation,
    },
    ThroughCut {
        request: ThroughCutRequest,
    },
    BlindPocket {
        request: BlindPocketRequest,
    },
}

/// A requested operation (the typed definition of one edit).
pub type NativeRequest = NativeOperation;

impl NativeOperation {
    /// The cap selection and operation of a cap treatment.
    pub fn cap(&self) -> Option<(&NativeCapSelection, EdgeOperation)> {
        match self {
            Self::CapTreatment {
                selection,
                operation,
                ..
            } => Some((selection, *operation)),
            Self::PassageRound { .. }
            | Self::StockJunction { .. }
            | Self::ThroughCut { .. }
            | Self::BlindPocket { .. }
            | Self::TransverseProfile { .. } => None,
        }
    }

    /// The request of a through cut.
    pub fn cut(&self) -> Option<&ThroughCutRequest> {
        match self {
            Self::ThroughCut { request } => Some(request),
            Self::PassageRound { .. }
            | Self::StockJunction { .. }
            | Self::CapTreatment { .. }
            | Self::BlindPocket { .. }
            | Self::TransverseProfile { .. } => None,
        }
    }

    /// The request of a blind pocket.
    pub fn blind_pocket(&self) -> Option<&BlindPocketRequest> {
        match self {
            Self::BlindPocket { request } => Some(request),
            Self::PassageRound { .. }
            | Self::StockJunction { .. }
            | Self::CapTreatment { .. }
            | Self::ThroughCut { .. }
            | Self::TransverseProfile { .. } => None,
        }
    }
}

/// How an edit changed the partition into parents (recorded independently
/// of the engine).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PartitionChange {
    /// Same parents (some edited in place).
    Unchanged,
    /// Some parents deleted and replaced locally by new ones.
    LocalReplacement,
    /// The whole body planned again on another plan variant.
    Repartitioned,
}

impl PartitionChange {
    pub fn name(self) -> &'static str {
        match self {
            Self::Unchanged => "unchanged",
            Self::LocalReplacement => "local_replacement",
            Self::Repartitioned => "repartitioned",
        }
    }

    pub fn from_name(name: &str) -> Result<Self> {
        match name {
            "unchanged" => Ok(Self::Unchanged),
            "local_replacement" => Ok(Self::LocalReplacement),
            "repartitioned" => Ok(Self::Repartitioned),
            _ => Err("native_history_unknown_partition_change"),
        }
    }
}

/// The engine that built the state after an edit.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EditEngine {
    /// `edit_cap` on the previous state (same partition).
    NativeParentEdit,
    /// A local replacement of parents required by a topological change
    /// (`through_cut`), the other parents unchanged.
    NativeTopologyEdit,
    /// The definition rebuilt by the section path after a native refusal.
    SectionRebuild {
        variant: usize,
        on_base_plan: bool,
        reason: String,
    },
}

/// Refusals of the native editor that admit a reported rebuild: the map
/// folds on the existing partition, or its certificate is incomplete.
const FALLBACK: [&str; 2] = ["native_cap_cell_folds", "native_cap_cell_inconclusive"];

/// Refusals of the local through cut that admit a reported rebuild (D10):
/// the circle was located in the material, but it cannot be cut inside one
/// untreated parent (the parent was moved by a treatment, the circle
/// crosses its boundary, or the local ring cannot be built or certified).
/// The rebuild itself requires the proof of independence from every
/// earlier treatment (`cut_rebuild`).
const CUT_FALLBACK: [&str; 11] = [
    "through_cut_parent_treated",
    "through_cut_parent_not_plain",
    "through_cut_crosses_parent_boundary",
    "through_cut_clearance_inconclusive",
    "through_cut_spans_layers",
    "through_cut_corners_not_around_hole",
    "through_cut_side_not_visible",
    "through_cut_arc_split",
    "through_cut_cell_not_certified",
    "through_cut_split_cap_region",
    "through_cut_coefficients_exceed_storage",
];

impl EditEngine {
    /// The partition change an engine implies when none was recorded.
    pub fn default_partition_change(&self) -> PartitionChange {
        match self {
            Self::NativeParentEdit => PartitionChange::Unchanged,
            Self::NativeTopologyEdit => PartitionChange::LocalReplacement,
            Self::SectionRebuild { on_base_plan, .. } => {
                if *on_base_plan {
                    PartitionChange::Unchanged
                } else {
                    PartitionChange::Repartitioned
                }
            }
        }
    }
}

/// One edit: the typed operation, the engine, the partition change and the
/// provenance of parents on its operand (`changed`: new or edited parents,
/// `deleted`: parents of the operand that no longer exist).
#[derive(Clone, Debug, PartialEq)]
pub struct NativeEdit {
    pub operation: NativeOperation,
    pub engine: EditEngine,
    pub partition_change: PartitionChange,
    pub changed: Vec<String>,
    pub deleted: Vec<String>,
}

impl NativeEdit {
    /// The cap selection and operation of a cap treatment edit.
    pub fn cap(&self) -> Option<(&NativeCapSelection, EdgeOperation)> {
        self.operation.cap()
    }
}

/// A body rebuilt by another path, with its plan.
pub struct Rebuilt {
    pub body: NurbsBody,
    pub variant: usize,
    pub on_base_plan: bool,
}

/// Where a history gets what it cannot derive natively: the base body (when
/// it was not kept) and the rebuild of a request list after a fold.
pub trait Source {
    fn base(&self) -> Result<NurbsBody>;
    fn section_definition(&self) -> Option<&super::SectionHistory> {
        None
    }
    fn rebuild(&self, requests: &[NativeRequest]) -> Result<Rebuilt>;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum CrossingPolicy {
    Layered,
    Compact,
    Local,
    Tangent,
    Balanced,
}

#[derive(Clone, Debug, PartialEq)]
pub struct NativeHistory {
    pub(crate) crossing_policy: CrossingPolicy,
    edits: Vec<NativeEdit>,
    /// `states[k]`: the body after the first `k` edits, when known.
    states: Vec<Option<std::sync::Arc<NurbsBody>>>,
}

/// Parents of `after` that are new or differ from the same id in `before`.
fn changed(before: &NurbsBody, after: &NurbsBody) -> Vec<String> {
    after
        .parents
        .iter()
        .filter(|p| !before.parents.iter().any(|q| q == *p))
        .map(|p| p.id.clone())
        .collect()
}

/// Ids of parents of `before` that no longer exist in `after`.
fn deleted(before: &NurbsBody, after: &NurbsBody) -> Vec<String> {
    before
        .parents
        .iter()
        .filter(|p| !after.parents.iter().any(|q| q.id == p.id))
        .map(|p| p.id.clone())
        .collect()
}

/// Ids of parents of `before` that do not exist byte-identical in `after`.
fn replaced(before: &NurbsBody, after: &NurbsBody) -> Vec<String> {
    before
        .parents
        .iter()
        .filter(|p| !after.parents.iter().any(|q| q == *p))
        .map(|p| p.id.clone())
        .collect()
}

fn pocket_entry_candidates(
    body: &NurbsBody,
    request: &BlindPocketRequest,
    upper: bool,
) -> Result<Vec<(String, String)>> {
    let mut candidates = Vec::<(String, String)>::new();
    for region in &body.boundary_regions {
        if region.region.axis != 2
            || region.region.upper != upper
            || design_face_identity(region).as_deref() != Ok(request.entry_face_identity.as_str())
        {
            continue;
        }
        let candidate = (region.region.parent_id.clone(), region.feature.clone());
        if !candidates.contains(&candidate) {
            candidates.push(candidate);
        }
    }
    if candidates.is_empty() {
        return Err("blind_pocket_entry_region_not_found");
    }
    candidates.sort_by_key(|(parent, feature)| {
        (
            request.entry_region.as_ref() != Some(feature),
            request.target_parent_hint.as_ref() != Some(parent),
            parent.clone(),
        )
    });
    let mut unique_candidates = Vec::new();
    for candidate in candidates {
        if !unique_candidates
            .iter()
            .any(|(parent, _): &(String, String)| parent == &candidate.0)
        {
            unique_candidates.push(candidate);
        }
    }
    Ok(unique_candidates)
}

fn resolve_blind_pocket(
    body: &NurbsBody,
    request: &BlindPocketRequest,
) -> Result<(BlindPocketRequest, BlindPocketEdit, String)> {
    if request.host_entry_face.is_empty()
        || request.entry_face_identity.is_empty()
        || request.sketch_feature.is_empty()
        || request.entities.is_empty()
        || !request
            .entities
            .iter()
            .any(|entity| entity == &request.pocket.entity)
    {
        return Err("blind_pocket_history_provenance_missing");
    }
    super::through_cut::validate_pocket_frame(&request.frame)
        .map_err(|_| "blind_pocket_history_frame_invalid")?;
    let upper = request.pocket.entry == PocketEntry::Upper;
    let candidates = pocket_entry_candidates(body, request, upper)?;
    let mut accepted = Vec::<(String, String, BlindPocketEdit)>::new();
    let mut first_refusal = None;
    for (parent_id, feature) in candidates {
        let result = if body.parents.len() == 1 && body.parents[0].id == parent_id {
            blind_pocket(body, &request.pocket, &request.frame)
        } else {
            super::blind_pocket_in_connected_body(body, &parent_id, &request.pocket, &request.frame)
        };
        match result {
            Ok(edit) if edit.replaced == parent_id => accepted.push((parent_id, feature, edit)),
            Ok(_) => return Err("blind_pocket_resolved_parent_mismatch"),
            Err(reason) => {
                first_refusal.get_or_insert(reason);
            }
        };
    }
    if accepted.len() != 1 {
        return Err(if accepted.is_empty() {
            first_refusal.unwrap_or("blind_pocket_support_not_found")
        } else {
            "blind_pocket_support_ambiguous"
        });
    }
    let (parent, entry_region, edit) = accepted.pop().expect("one candidate");
    let mut resolved = request.clone();
    resolved.entry_region = Some(entry_region.clone());
    resolved.target_parent_hint = Some(parent);
    Ok((resolved, edit, entry_region))
}

fn validate_pocket_rim_context(body: &NurbsBody, request: &BlindPocketRequest) -> Result<()> {
    super::through_cut::validate_pocket_frame(&request.frame)
        .map_err(|_| "blind_pocket_history_frame_invalid")?;
    let entry_region = request
        .entry_region
        .as_ref()
        .ok_or("blind_pocket_entry_region_not_normalized")?;
    if request.host_entry_face.is_empty() || request.target_parent_hint.is_none() {
        return Err("blind_pocket_history_provenance_missing");
    }
    let upper = request.pocket.entry == PocketEntry::Upper;
    let entry_present = body.boundary_regions.iter().any(|region| {
        &region.feature == entry_region
            && region.region.axis == 2
            && region.region.upper == upper
            && design_face_identity(region).as_deref() == Ok(request.entry_face_identity.as_str())
    });
    let wall = format!("feature/{}/wall", request.pocket.contour);
    let wall_present = body.boundary_regions.iter().any(|region| {
        region.feature == wall
            && region
                .lineage
                .field("operation_id")
                .and_then(crate::json::Json::text)
                == Ok(request.pocket.operation_id.as_str())
            && region
                .lineage
                .field("sketch_entity_id")
                .and_then(crate::json::Json::text)
                == Ok(request.pocket.entity.as_str())
            && region
                .lineage
                .field("role")
                .and_then(crate::json::Json::text)
                == Ok("blind_wall")
    });
    if !entry_present || !wall_present {
        return Err("blind_pocket_rim_context_mismatch");
    }
    Ok(())
}

fn apply_blind_pocket_rim(
    body: &NurbsBody,
    request: &BlindPocketRequest,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
) -> Result<NativeCapEdit> {
    if selection.wall_feature != format!("feature/{}/wall", request.pocket.contour) {
        return Err("blind_pocket_rim_request_missing");
    }
    validate_pocket_rim_context(body, request)?;
    if selection.upper != (request.pocket.entry == PocketEntry::Upper) {
        return super::native_cap::chamfer_pocket_floor(body, request, selection, operation);
    }
    edit_blind_pocket_opening_rim(body, selection, &request.frame, operation)
}

fn record_edit(
    state: &NurbsBody,
    cut_in_definition: bool,
    operation: NativeOperation,
    body: NurbsBody,
    engine: EditEngine,
    changed: Vec<String>,
    pocket_construction: Option<PocketConstruction>,
) -> (NurbsBody, NativeEdit, Option<PocketConstruction>) {
    let partition_change = match engine {
        EditEngine::SectionRebuild { .. } if cut_in_definition => PartitionChange::Repartitioned,
        _ => engine.default_partition_change(),
    };
    // A repartitioned state replaces every parent that is not byte-identical.
    let deleted = if partition_change == PartitionChange::Repartitioned {
        replaced(state, &body)
    } else {
        deleted(state, &body)
    };
    let edit = NativeEdit {
        operation,
        partition_change,
        engine,
        changed,
        deleted,
    };
    (body, edit, pocket_construction)
}

fn pocket_for_rim<'a>(
    requests: &'a [NativeRequest],
    selection: &NativeCapSelection,
) -> Option<&'a BlindPocketRequest> {
    let contour = selection
        .wall_feature
        .strip_prefix("feature/")?
        .strip_suffix("/wall")?;
    requests[..requests.len().saturating_sub(1)]
        .iter()
        .rev()
        .filter_map(NativeOperation::blind_pocket)
        .find(|request| request.pocket.contour == contour)
}

fn apply_cap_fallback(
    state: &NurbsBody,
    requests: &[NativeRequest],
    source: Option<&dyn Source>,
    cut_in_definition: bool,
    operation: NativeOperation,
    reason: &'static str,
) -> Result<(NurbsBody, NativeEdit, Option<PocketConstruction>)> {
    if requests
        .iter()
        .any(|request| matches!(request, NativeOperation::BlindPocket { .. }))
    {
        return Err("blind_pocket_section_rebuild_unsupported");
    }
    let source = source.ok_or(reason)?;
    let rebuilt = source.rebuild(requests).map_err(|_| reason)?;
    let changed = changed(state, &rebuilt.body);
    Ok(record_edit(
        state,
        cut_in_definition,
        operation,
        rebuilt.body,
        EditEngine::SectionRebuild {
            variant: rebuilt.variant,
            on_base_plan: rebuilt.on_base_plan,
            reason: reason.into(),
        },
        changed,
        None,
    ))
}

pub(super) fn selective_wall(body: &NurbsBody, feature: &str) -> bool {
    feature.starts_with("outer/")
        || body.boundary_regions.iter().any(|r| {
            r.feature == feature
                && r.lineage.field("role").and_then(crate::json::Json::text) == Ok("through_wall")
        })
}

fn apply_cap_treatment(
    crossing_policy: CrossingPolicy,
    state: &NurbsBody,
    requests: &[NativeRequest],
    source: Option<&dyn Source>,
    cut_in_definition: bool,
    selection: &NativeCapSelection,
    edge_operation: EdgeOperation,
    entities: &[String],
) -> Result<(NurbsBody, NativeEdit, Option<PocketConstruction>)> {
    let operation = requests.last().expect("request exists").clone();
    if !entities.is_empty() && !selective_wall(state, &selection.wall_feature) {
        return Err("partial_cap_requires_stock");
    }
    if let [NativeOperation::TransverseProfile { request }, prior @ .., _] = requests {
        if selection.wall_feature == format!("feature/{}/wall", request.contour) {
            if !matches!(
                crossing_policy,
                CrossingPolicy::Tangent | CrossingPolicy::Balanced
            ) {
                return Err("transverse_opening_requires_new_cut");
            }
            let section = source
                .and_then(Source::section_definition)
                .ok_or("native_cap_no_plain_span")?;
            let apply = if crossing_policy == CrossingPolicy::Balanced {
                super::transverse_profile::opening::apply::<true>
            } else {
                super::transverse_profile::opening::apply::<false>
            };
            let body = apply(section, request, prior, selection, edge_operation)?;
            // The new slab changes the sweep partition. Even a reused
            // parent name is retired when its controls have changed.
            let edit = NativeEdit {
                operation,
                engine: EditEngine::NativeTopologyEdit,
                partition_change: PartitionChange::Repartitioned,
                changed: changed(state, &body),
                deleted: replaced(state, &body),
            };
            return Ok((body, edit, None));
        }
    }
    if let Some(pocket) = pocket_for_rim(requests, selection) {
        let rim = apply_blind_pocket_rim(state, pocket, selection, edge_operation)?;
        return Ok(record_edit(
            state,
            cut_in_definition,
            operation,
            rim.body,
            EditEngine::NativeParentEdit,
            rim.changed,
            None,
        ));
    }
    let links = match source.and_then(Source::section_definition) {
        Some(section) if !entities.is_empty() => section.profile_links(
            super::native_feature::contour_of(&selection.wall_feature)?,
            entities,
        )?,
        _ => vec![],
    };
    let apply = |body: &NurbsBody| {
        if entities.is_empty() {
            edit_cap(body, selection, edge_operation)
        } else {
            super::native_cap::edit_incident(body, selection, edge_operation, entities, &links)
        }
    };
    // An opposite perimeter treatment leaves the other terminal columns
    // available. Keep the existing band and cut on the current body.
    if let [NativeOperation::TransverseProfile { request }, NativeOperation::CapTreatment {
        selection: prior, ..
    }, _] = requests
    {
        if selection.wall_feature.starts_with("outer/")
            && prior.wall_feature == selection.wall_feature
            && selection.upper != prior.upper
        {
            let section = source
                .and_then(Source::section_definition)
                .ok_or("native_cap_no_plain_span")?;
            let [_, b] = super::caps::sizes(edge_operation)?;
            let body = super::transverse_profile::perforated::opposite_cap(
                state,
                section,
                request,
                selection.upper,
                &b,
                |band| Ok(apply(band)?.body),
            )?;
            let changes = changed(state, &body);
            return Ok(record_edit(
                state,
                cut_in_definition,
                operation,
                body,
                EditEngine::NativeTopologyEdit,
                changes,
                None,
            ));
        }
    }
    match apply(state) {
        Err(reason @ "partial_cap_chamfer_inside_fillet") if !links.is_empty() => {
            let [prefix @ .., NativeOperation::CapTreatment {
                selection: old,
                operation: round @ EdgeOperation::Fillet { .. },
                entities: prior,
            }, _] = requests
            else {
                return Err(reason);
            };
            if old != selection
                || links.len() != 1
                || prior.len() != 1
                || entities.len() != 1
                || !links[0].1.contains(&prior[0])
                || prior == entities
            {
                return Err(reason);
            }
            let source = source.ok_or(reason)?;
            let mut original = NativeHistory::new(source.base()?)?;
            original.crossing_policy = crossing_policy;
            original.replay(0, prefix.to_vec(), Some(source))?;
            let body = super::native_cap::short_bevel(
                original.body(),
                selection,
                (*round, prior),
                (edge_operation, entities),
                &links,
            )?;
            let changes = changed(state, &body);
            Ok(record_edit(
                state,
                cut_in_definition,
                operation,
                body,
                EditEngine::NativeParentEdit,
                changes,
                None,
            ))
        }
        Err("native_cap_no_plain_span")
            if matches!(
                requests.iter().rev().nth(1),
                Some(NativeOperation::TransverseProfile { .. })
            ) =>
        {
            let [a, b] = super::caps::sizes(edge_operation)?;
            if let [NativeOperation::TransverseProfile { request }, _] = requests {
                if selection.wall_feature.starts_with("outer/")
                    && source
                        .and_then(Source::section_definition)
                        .is_some_and(|s| {
                            s.recipe()
                                .and_then(|r| Ok(!r.field("operations")?.items()?.is_empty()))
                                .unwrap_or(false)
                        })
                {
                    let section = source
                        .and_then(Source::section_definition)
                        .ok_or("native_cap_no_plain_span")?;
                    let body = super::transverse_profile::perforated::cap(
                        state,
                        section,
                        request,
                        selection.upper,
                        &b,
                        |band| Ok(apply(band)?.body),
                    )?;
                    let changes = changed(state, &body);
                    return Ok(record_edit(
                        state,
                        cut_in_definition,
                        operation,
                        body,
                        EditEngine::NativeTopologyEdit,
                        changes,
                        None,
                    ));
                }
            }
            let isolated = super::transverse_profile::crossing::isolate(
                state,
                source
                    .and_then(Source::section_definition)
                    .ok_or("native_cap_no_plain_span")?,
                &requests[..requests.len() - 1],
                &a + &a,
            )?;
            let edit = apply(&isolated)?;
            let changes = changed(state, &edit.body);
            Ok(record_edit(
                state,
                cut_in_definition,
                operation,
                edit.body,
                EditEngine::NativeTopologyEdit,
                changes,
                None,
            ))
        }

        Ok(edit) => Ok(record_edit(
            state,
            cut_in_definition,
            operation,
            edit.body,
            EditEngine::NativeParentEdit,
            edit.changed,
            None,
        )),
        Err(reason) if entities.is_empty() && FALLBACK.contains(&reason) => apply_cap_fallback(
            state,
            requests,
            source,
            cut_in_definition,
            operation,
            reason,
        ),
        Err(reason) => Err(reason),
    }
}

fn apply_cut_fallback(
    state: &NurbsBody,
    requests: &[NativeRequest],
    source: Option<&dyn Source>,
    cut_in_definition: bool,
    operation: NativeOperation,
    reason: &'static str,
) -> Result<(NurbsBody, NativeEdit, Option<PocketConstruction>)> {
    if requests
        .iter()
        .any(|request| matches!(request, NativeOperation::BlindPocket { .. }))
    {
        return Err("blind_pocket_section_rebuild_unsupported");
    }
    let source = source.ok_or(reason)?;
    let rebuilt = source.rebuild(requests)?;
    let changed = changed(state, &rebuilt.body);
    Ok(record_edit(
        state,
        cut_in_definition,
        operation,
        rebuilt.body,
        EditEngine::SectionRebuild {
            variant: rebuilt.variant,
            on_base_plan: rebuilt.on_base_plan,
            reason: reason.into(),
        },
        changed,
        None,
    ))
}

fn apply_cut(
    state: &NurbsBody,
    requests: &[NativeRequest],
    source: Option<&dyn Source>,
    cut_in_definition: bool,
    request: &ThroughCutRequest,
) -> Result<(NurbsBody, NativeEdit, Option<PocketConstruction>)> {
    let operation = requests.last().expect("request exists").clone();
    match through_cut(state, &request.cut) {
        Ok(edit) => Ok(record_edit(
            state,
            cut_in_definition,
            operation,
            edit.body,
            EditEngine::NativeTopologyEdit,
            edit.created,
            None,
        )),
        Err(reason) if CUT_FALLBACK.contains(&reason) => apply_cut_fallback(
            state,
            requests,
            source,
            cut_in_definition,
            operation,
            reason,
        ),
        Err(reason) => Err(reason),
    }
}

fn apply_blind_pocket(
    state: &NurbsBody,
    cut_in_definition: bool,
    request: &BlindPocketRequest,
) -> Result<(NurbsBody, NativeEdit, Option<PocketConstruction>)> {
    let (resolved, edit, _) = resolve_blind_pocket(state, request)?;
    let construction = edit.construction.clone();
    Ok(record_edit(
        state,
        cut_in_definition,
        NativeOperation::BlindPocket { request: resolved },
        edit.body,
        EditEngine::NativeTopologyEdit,
        edit.created,
        Some(construction),
    ))
}

/// Apply the last request of `requests` to `state`.
fn apply(
    crossing_policy: CrossingPolicy,
    state: &NurbsBody,
    requests: &[NativeRequest],
    source: Option<&dyn Source>,
) -> Result<(NurbsBody, NativeEdit, Option<PocketConstruction>)> {
    let request = requests.last().ok_or("native_history_empty_request")?;
    let cut_in_definition = super::cut_rebuild::has_cut(requests);
    match request {
        NativeOperation::TransverseProfile { request: profile } => {
            profile.validate()?;
            if !state
                .boundary_regions
                .iter()
                .any(|r| lateral_identity(r).as_deref() == Ok(profile.entry_face_identity.as_str()))
            {
                return Err("transverse_profile_support_not_found");
            }
            let section = source
                .and_then(Source::section_definition)
                .ok_or("transverse_profile_requires_section_definition")?;
            let construct = if crossing_policy == CrossingPolicy::Layered {
                super::transverse_profile_cut
            } else if crossing_policy == CrossingPolicy::Local {
                super::transverse_profile::local_cut::<false, false>
            } else if crossing_policy == CrossingPolicy::Tangent {
                super::transverse_profile::local_cut::<true, false>
            } else if crossing_policy == CrossingPolicy::Balanced {
                super::transverse_profile::local_cut::<true, true>
            } else {
                super::transverse_profile_cut_compact
            };
            let body = construct(
                state,
                section,
                &requests[..requests.len() - 1],
                &profile.contour,
                &profile.entry_face_identity,
                &profile.frame,
                &profile.depth,
                &profile.profile,
            )?;
            let edit = NativeEdit {
                operation: request.clone(),
                engine: EditEngine::NativeTopologyEdit,
                partition_change: PartitionChange::Repartitioned,
                changed: changed(state, &body),
                deleted: replaced(state, &body),
            };
            Ok((body, edit, None))
        }
        NativeOperation::PassageRound { key, operation } => {
            let body = super::native_cap::passage::apply(state, key, *operation)?;
            let changes = changed(state, &body);
            Ok(record_edit(
                state,
                cut_in_definition,
                request.clone(),
                body,
                EditEngine::NativeTopologyEdit,
                changes,
                None,
            ))
        }
        NativeOperation::StockJunction {
            selection,
            entities,
            operation,
            with_cap,
        } => {
            let body = super::native_cap::junction::apply(
                state, selection, entities, *operation, *with_cap,
            )?;
            let changes = changed(state, &body);
            Ok(record_edit(
                state,
                cut_in_definition,
                request.clone(),
                body,
                EditEngine::NativeParentEdit,
                changes,
                None,
            ))
        }
        NativeOperation::CapTreatment {
            entities,
            selection,
            operation,
        } => apply_cap_treatment(
            crossing_policy,
            state,
            requests,
            source,
            cut_in_definition,
            selection,
            *operation,
            entities,
        ),
        NativeOperation::ThroughCut { request } => {
            apply_cut(state, requests, source, cut_in_definition, request)
        }
        NativeOperation::BlindPocket { request } => {
            apply_blind_pocket(state, cut_in_definition, request)
        }
    }
}

impl NativeHistory {
    /// A history on a base body (validated structurally).
    pub fn new(base: NurbsBody) -> Result<Self> {
        Self::shared(base.into())
    }

    pub(super) fn shared(base: std::sync::Arc<NurbsBody>) -> Result<Self> {
        base.validate_structure()?;
        Ok(Self {
            crossing_policy: CrossingPolicy::Compact,
            edits: Vec::new(),
            states: vec![Some(base)],
        })
    }

    /// A history read back from a stored current state: the edits as
    /// recorded, the current body, no intermediate state.
    pub fn restore(edits: Vec<NativeEdit>, current: NurbsBody) -> Result<Self> {
        current.validate_structure()?;
        let mut states = vec![None; edits.len() + 1];
        states[edits.len()] = Some(current.into());
        Ok(Self {
            edits,
            states,
            crossing_policy: CrossingPolicy::Compact,
        })
    }

    /// The current native body.
    pub fn body(&self) -> &NurbsBody {
        self.states
            .last()
            .and_then(Option::as_deref)
            .expect("current state")
    }

    pub fn edits(&self) -> &[NativeEdit] {
        &self.edits
    }

    fn requests(&self) -> Vec<NativeRequest> {
        self.edits.iter().map(|e| e.operation.clone()).collect()
    }

    /// The state after the first `k` edits (replayed when not kept).
    pub fn state(&self, k: usize, source: Option<&dyn Source>) -> Result<NurbsBody> {
        let mut prefix = self.prefix(k, source)?;
        Ok(std::sync::Arc::unwrap_or_clone(
            prefix.pop().flatten().expect("requested state"),
        ))
    }

    /// Build a transaction-local prefix. Keep every regenerated state for
    /// subsequent edits only if the entire transaction succeeds.
    fn prefix(
        &self,
        k: usize,
        source: Option<&dyn Source>,
    ) -> Result<Vec<Option<std::sync::Arc<NurbsBody>>>> {
        let mut states = self
            .states
            .get(..=k)
            .ok_or("native_history_unknown_edit")?
            .to_vec();
        if states[k].is_some() {
            return Ok(states);
        }
        let start = match states.iter().rposition(Option::is_some) {
            Some(i) => i,
            None => {
                states[0] = Some(
                    source
                        .ok_or("native_history_state_unavailable")?
                        .base()?
                        .into(),
                );
                0
            }
        };
        let requests: Vec<_> = self.edits[..k]
            .iter()
            .map(|e| e.operation.clone())
            .collect();
        for i in start..k {
            let previous = states[i].as_deref().expect("known state");
            states[i + 1] = Some(
                apply(self.crossing_policy, previous, &requests[..=i], source)?
                    .0
                    .into(),
            );
        }
        Ok(states)
    }

    /// Apply a new cap edit to the current body (no fallback).
    pub fn push(&mut self, selection: NativeCapSelection, operation: EdgeOperation) -> Result<()> {
        self.push_with(selection, operation, None)
    }

    /// Apply a new cap edit; a fold may be rebuilt by `source` (reported).
    pub fn push_with(
        &mut self,
        selection: NativeCapSelection,
        operation: EdgeOperation,
        source: Option<&dyn Source>,
    ) -> Result<()> {
        self.push_operation(
            NativeOperation::CapTreatment {
                entities: vec![],
                selection,
                operation,
            },
            source,
        )
    }

    /// Apply a new typed operation to the current body; all or nothing.
    pub fn push_operation(
        &mut self,
        operation: NativeOperation,
        source: Option<&dyn Source>,
    ) -> Result<()> {
        self.push_operation_report(operation, source).map(|_| ())
    }

    /// Apply a typed operation and return any non-persistent construction
    /// diagnostic produced for the transaction.
    pub fn push_operation_report(
        &mut self,
        operation: NativeOperation,
        source: Option<&dyn Source>,
    ) -> Result<Option<PocketConstruction>> {
        let mut requests = self.requests();
        requests.push(operation);
        let (body, edit, diagnostic) = apply(self.crossing_policy, self.body(), &requests, source)?;
        self.edits.push(edit);
        self.states.push(Some(body.into()));
        Ok(diagnostic)
    }

    /// Drop the last edit (its operand is kept exactly when known).
    pub fn undo(&mut self, source: Option<&dyn Source>) -> Result<Option<NativeEdit>> {
        if self.edits.is_empty() {
            return Ok(None);
        }
        let k = self.edits.len() - 1;
        let previous = self.prefix(k, source)?;
        let edit = self.edits.pop();
        self.states = previous;
        Ok(edit)
    }

    /// Replace the operation of edit `k` and replay the later edits.
    pub fn replace(&mut self, k: usize, operation: EdgeOperation) -> Result<()> {
        self.replace_with(k, operation, None)
    }

    pub fn replace_with(
        &mut self,
        k: usize,
        operation: EdgeOperation,
        source: Option<&dyn Source>,
    ) -> Result<()> {
        let mut list = self.requests();
        match list.get_mut(k).ok_or("native_history_unknown_edit")? {
            NativeOperation::PassageRound { operation: o, .. }
            | NativeOperation::StockJunction { operation: o, .. }
            | NativeOperation::CapTreatment { operation: o, .. } => *o = operation,
            NativeOperation::ThroughCut { .. }
            | NativeOperation::BlindPocket { .. }
            | NativeOperation::TransverseProfile { .. } => {
                return Err("native_history_not_a_cap_edit")
            }
        }
        self.replay(k, list, source).map(|_| ())
    }

    /// Replace edit `k` by another typed operation and replay the later
    /// edits; all or nothing.
    pub fn replace_operation(
        &mut self,
        k: usize,
        operation: NativeOperation,
        source: Option<&dyn Source>,
    ) -> Result<()> {
        self.replace_operation_report(k, operation, source)
            .map(|_| ())
    }

    /// Replace a typed operation and return its transient construction
    /// diagnostic, when the replaced operation is a blind pocket.
    pub fn replace_operation_report(
        &mut self,
        k: usize,
        operation: NativeOperation,
        source: Option<&dyn Source>,
    ) -> Result<Option<PocketConstruction>> {
        let mut list = self.requests();
        *list.get_mut(k).ok_or("native_history_unknown_edit")? = operation;
        self.replay(k, list, source)
    }

    /// Remove edit `k` and replay the later edits.
    pub fn remove(&mut self, k: usize) -> Result<()> {
        self.remove_with(k, None)
    }

    pub fn remove_with(&mut self, k: usize, source: Option<&dyn Source>) -> Result<()> {
        if k >= self.edits.len() {
            return Err("native_history_unknown_edit");
        }
        let mut list = self.requests();
        list.remove(k);
        self.replay(k, list, source).map(|_| ())
    }

    /// Replace edits `k..` by `list[k..]`, applied from the state before
    /// `k`; all or nothing.
    pub(super) fn replay(
        &mut self,
        k: usize,
        list: Vec<NativeRequest>,
        source: Option<&dyn Source>,
    ) -> Result<Option<PocketConstruction>> {
        let mut states = self.prefix(k, source)?;
        let mut edits = Vec::with_capacity(list.len() - k);
        let mut target_diagnostic = None;
        for i in k..list.len() {
            let state = states.last().and_then(Option::as_ref).expect("state");
            let (body, edit, diagnostic) = apply(self.crossing_policy, state, &list[..=i], source)?;
            if i == k {
                target_diagnostic = diagnostic;
            }
            edits.push(edit);
            states.push(Some(body.into()));
        }
        self.edits.truncate(k);
        self.edits.extend(edits);
        self.states = states;
        Ok(target_diagnostic)
    }

    /// Replay every request on a new base (a section change below the
    /// native edits); all or nothing.
    pub fn rebase(&mut self, base: NurbsBody, source: Option<&dyn Source>) -> Result<()> {
        base.validate_structure()?;
        let list = self.requests();
        let mut next = Self {
            crossing_policy: self.crossing_policy,
            edits: Vec::new(),
            states: vec![Some(base.into())],
        };
        next.replay(0, list, source)?;
        *self = next;
        Ok(())
    }
}
