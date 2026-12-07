//! History of native edits on a base body (decision
//! `docs/decisions/2026-12-06-native-edit-history.md`, option A, amended by
//! `docs/decisions/2026-12-07-native-history-storage.md`): an ordered list
//! of cap edits, each applied by `edit_cap` to the native result of the
//! previous one.
//!
//! Every edit records the engine that built its state:
//! `NativeParentEdit` (the parents of the previous state edited in place) or
//! `SectionRebuild` (D-S3.2: the native edit folds or cannot be certified on
//! the existing partition, and a `Source` rebuilt the whole definition up to
//! this edit on another plan variant; reported, with its reason). Nothing
//! else falls back: any other refusal refuses the transaction.
//!
//! States are kept per prefix when known (`None` when the history was read
//! back from a stored current state); a missing state is rebuilt from the
//! base by replaying the recorded requests. Replacing or removing edit `k`
//! replays the later edits from the state before `k`; if one no longer
//! applies, the whole transaction is refused and the history is left
//! unchanged. Selections are semantic (the design feature of the walls and
//! the cap side), so the support of a replayed edit is re-derived.

use super::native_cap::{edit_cap, NativeCapSelection};
use crate::edge_ops::EdgeOperation;
use crate::nurbs_body::NurbsBody;

type Result<T> = std::result::Result<T, &'static str>;

/// A requested cap edit.
pub type NativeRequest = (NativeCapSelection, EdgeOperation);

/// The engine that built the state after an edit.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EditEngine {
    /// `edit_cap` on the previous state (same partition).
    NativeParentEdit,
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

/// One edit with the engine and the parents it changed on its operand.
#[derive(Clone, Debug, PartialEq)]
pub struct NativeEdit {
    pub selection: NativeCapSelection,
    pub operation: EdgeOperation,
    pub engine: EditEngine,
    pub changed: Vec<String>,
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

/// Apply the last request of `requests` to `state`.
fn apply(
    state: &NurbsBody,
    requests: &[NativeRequest],
    source: Option<&dyn Source>,
) -> Result<(NurbsBody, NativeEdit)> {
    let (selection, operation) = requests.last().ok_or("native_history_empty_request")?;
    let edit = |body: NurbsBody, engine: EditEngine, changed: Vec<String>| {
        let edit = NativeEdit {
            selection: selection.clone(),
            operation: *operation,
            engine,
            changed,
        };
        (body, edit)
    };
    match edit_cap(state, selection, *operation) {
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
        self.edits
            .iter()
            .map(|e| (e.selection.clone(), e.operation))
            .collect()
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

    /// Apply a new edit to the current body (no fallback).
    pub fn push(&mut self, selection: NativeCapSelection, operation: EdgeOperation) -> Result<()> {
        self.push_with(selection, operation, None)
    }

    /// Apply a new edit; a fold may be rebuilt by `source` (reported).
    pub fn push_with(
        &mut self,
        selection: NativeCapSelection,
        operation: EdgeOperation,
        source: Option<&dyn Source>,
    ) -> Result<()> {
        let mut requests = self.requests();
        requests.push((selection, operation));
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
        list.get_mut(k).ok_or("native_history_unknown_edit")?.1 = operation;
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
