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

use super::native_cap::{edit_cap, NativeCapSelection};
use super::through_cut::{through_cut, ThroughCut};
use crate::edge_ops::EdgeOperation;
use crate::nurbs_body::NurbsBody;

type Result<T> = std::result::Result<T, &'static str>;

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

/// A typed native operation (owner contract of 2026-12-07).
#[derive(Clone, Debug, PartialEq)]
pub enum NativeOperation {
    CapTreatment {
        selection: NativeCapSelection,
        operation: EdgeOperation,
    },
    ThroughCut {
        request: ThroughCutRequest,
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
            } => Some((selection, *operation)),
            Self::ThroughCut { .. } => None,
        }
    }

    /// The request of a through cut.
    pub fn cut(&self) -> Option<&ThroughCutRequest> {
        match self {
            Self::ThroughCut { request } => Some(request),
            Self::CapTreatment { .. } => None,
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
    fn rebuild(&self, requests: &[NativeRequest]) -> Result<Rebuilt>;
}

#[derive(Clone, Debug, PartialEq)]
pub struct NativeHistory {
    edits: Vec<NativeEdit>,
    /// `states[k]`: the body after the first `k` edits, when known.
    states: Vec<Option<NurbsBody>>,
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

/// Apply the last request of `requests` to `state`.
fn apply(
    state: &NurbsBody,
    requests: &[NativeRequest],
    source: Option<&dyn Source>,
) -> Result<(NurbsBody, NativeEdit)> {
    let request = requests.last().ok_or("native_history_empty_request")?;
    // A rebuilt definition with a through cut plans a section with more
    // holes than the state: the partition changed, whatever the plan variant.
    let cut_in_definition = super::cut_rebuild::has_cut(requests);
    let edit = |body: NurbsBody, engine: EditEngine, changed: Vec<String>| {
        let partition_change = match engine {
            EditEngine::SectionRebuild { .. } if cut_in_definition => {
                PartitionChange::Repartitioned
            }
            _ => engine.default_partition_change(),
        };
        // A repartitioned state replaces every parent of the operand that
        // does not survive byte-identical, even when a new parent reuses its
        // id (the planner names parents by plan position).
        let deleted = if partition_change == PartitionChange::Repartitioned {
            replaced(state, &body)
        } else {
            deleted(state, &body)
        };
        let edit = NativeEdit {
            operation: request.clone(),
            partition_change,
            engine,
            changed,
            deleted,
        };
        (body, edit)
    };
    let (selection, operation) = match request {
        NativeOperation::CapTreatment {
            selection,
            operation,
        } => (selection, *operation),
        NativeOperation::ThroughCut { request } => {
            return match through_cut(state, &request.cut) {
                Ok(e) => Ok(edit(e.body, EditEngine::NativeTopologyEdit, e.created)),
                Err(reason) if CUT_FALLBACK.contains(&reason) => {
                    let source = source.ok_or(reason)?;
                    // The rebuild's own refusal is reported: an independence
                    // refusal names the interaction, a section-path refusal
                    // names what the rebuild could not build.
                    let r = source.rebuild(requests)?;
                    let changed = changed(state, &r.body);
                    Ok(edit(
                        r.body,
                        EditEngine::SectionRebuild {
                            variant: r.variant,
                            on_base_plan: r.on_base_plan,
                            reason: reason.into(),
                        },
                        changed,
                    ))
                }
                Err(reason) => Err(reason),
            };
        }
    };
    match edit_cap(state, selection, operation) {
        Ok(e) => Ok(edit(e.body, EditEngine::NativeParentEdit, e.changed)),
        Err(reason) if FALLBACK.contains(&reason) => {
            let source = source.ok_or(reason)?;
            // The rebuild keeps every earlier request (no silent loss).
            let r = source.rebuild(requests).map_err(|_| reason)?;
            let changed = changed(state, &r.body);
            Ok(edit(
                r.body,
                EditEngine::SectionRebuild {
                    variant: r.variant,
                    on_base_plan: r.on_base_plan,
                    reason: reason.into(),
                },
                changed,
            ))
        }
        Err(reason) => Err(reason),
    }
}

impl NativeHistory {
    /// A history on a base body (validated structurally).
    pub fn new(base: NurbsBody) -> Result<Self> {
        base.validate_structure()?;
        Ok(Self {
            edits: Vec::new(),
            states: vec![Some(base)],
        })
    }

    /// A history read back from a stored current state: the edits as
    /// recorded, the current body, no intermediate state.
    pub fn restore(edits: Vec<NativeEdit>, current: NurbsBody) -> Result<Self> {
        current.validate_structure()?;
        let mut states = vec![None; edits.len() + 1];
        states[edits.len()] = Some(current);
        Ok(Self { edits, states })
    }

    /// The current native body.
    pub fn body(&self) -> &NurbsBody {
        self.states
            .last()
            .and_then(Option::as_ref)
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
        if let Some(Some(body)) = self.states.get(k) {
            return Ok(body.clone());
        }
        let known = (0..=k)
            .rev()
            .find(|&i| matches!(self.states.get(i), Some(Some(_))));
        let (start, mut body) = match known {
            Some(i) => (i, self.states[i].clone().expect("known state")),
            None => (0, source.ok_or("native_history_state_unavailable")?.base()?),
        };
        let requests = self.requests();
        for i in start..k {
            body = apply(&body, &requests[..=i], source)?.0;
        }
        Ok(body)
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
        let mut requests = self.requests();
        requests.push(operation);
        let (body, edit) = apply(self.body(), &requests, source)?;
        self.edits.push(edit);
        self.states.push(Some(body));
        Ok(())
    }

    /// Drop the last edit (its operand is kept exactly when known).
    pub fn undo(&mut self, source: Option<&dyn Source>) -> Result<Option<NativeEdit>> {
        if self.edits.is_empty() {
            return Ok(None);
        }
        let k = self.edits.len() - 1;
        let previous = self.state(k, source)?;
        let edit = self.edits.pop();
        self.states.pop();
        *self.states.last_mut().expect("state") = Some(previous);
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
            NativeOperation::CapTreatment { operation: o, .. } => *o = operation,
            NativeOperation::ThroughCut { .. } => return Err("native_history_not_a_cap_edit"),
        }
        self.replay(k, list, source)
    }

    /// Replace edit `k` by another typed operation and replay the later
    /// edits; all or nothing.
    pub fn replace_operation(
        &mut self,
        k: usize,
        operation: NativeOperation,
        source: Option<&dyn Source>,
    ) -> Result<()> {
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
        self.replay(k, list, source)
    }

    /// Replace edits `k..` by `list[k..]`, applied from the state before
    /// `k`; all or nothing.
    fn replay(
        &mut self,
        k: usize,
        list: Vec<NativeRequest>,
        source: Option<&dyn Source>,
    ) -> Result<()> {
        let start = self.state(k, source)?;
        let mut states = vec![Some(start)];
        let mut edits = Vec::with_capacity(list.len() - k);
        for i in k..list.len() {
            let state = states.last().and_then(Option::as_ref).expect("state");
            let (body, edit) = apply(state, &list[..=i], source)?;
            edits.push(edit);
            states.push(Some(body));
        }
        self.edits.truncate(k);
        self.edits.extend(edits);
        self.states.truncate(k);
        self.states.extend(states);
        Ok(())
    }

    /// Replay every request on a new base (a section change below the
    /// native edits); all or nothing.
    pub fn rebase(&mut self, base: NurbsBody, source: Option<&dyn Source>) -> Result<()> {
        base.validate_structure()?;
        let list = self.requests();
        let mut next = Self {
            edits: Vec::new(),
            states: vec![Some(base)],
        };
        next.replay(0, list, source)?;
        *self = next;
        Ok(())
    }
}
