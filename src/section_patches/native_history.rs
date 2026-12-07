//! History of native edits on a base body (decision
//! `docs/decisions/2026-12-06-native-edit-history.md`, option A): an ordered
//! list of cap edits, each applied by `edit_cap` to the native result of the
//! previous one, never by the planner.
//!
//! The native state after every prefix is kept, so appending costs one
//! native edit. Replacing or removing edit `k` replays from the state
//! before `k` with the modified list; if a later edit no longer applies, the
//! whole transaction is refused and the history is left unchanged.
//! Selections are geometric (the design feature of the walls and the cap
//! side), so the support of a replayed edit is re-derived from its new
//! operand.
//!
//! Persistence (sidecar, decision D3) is not part of this module.

use super::native_cap::{edit_cap, NativeCapSelection};
use crate::edge_ops::EdgeOperation;
use crate::nurbs_body::NurbsBody;

type Result<T> = std::result::Result<T, &'static str>;

/// One native edit with the parents it changed on its operand.
#[derive(Clone, Debug, PartialEq)]
pub struct NativeEdit {
    pub selection: NativeCapSelection,
    pub operation: EdgeOperation,
    pub changed: Vec<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct NativeHistory {
    edits: Vec<NativeEdit>,
    /// `states[k]`: the body after the first `k` edits (`states[0]`: base).
    states: Vec<NurbsBody>,
}

impl NativeHistory {
    /// A history on a base body (validated structurally).
    pub fn new(base: NurbsBody) -> Result<Self> {
        base.validate_structure()?;
        Ok(Self {
            edits: Vec::new(),
            states: vec![base],
        })
    }

    pub fn base(&self) -> &NurbsBody {
        &self.states[0]
    }

    /// The current native body.
    pub fn body(&self) -> &NurbsBody {
        self.states.last().expect("base state")
    }

    pub fn edits(&self) -> &[NativeEdit] {
        &self.edits
    }

    /// Apply a new edit to the current body.
    pub fn push(&mut self, selection: NativeCapSelection, operation: EdgeOperation) -> Result<()> {
        let edit = edit_cap(self.body(), &selection, operation)?;
        self.edits.push(NativeEdit {
            selection,
            operation,
            changed: edit.changed,
        });
        self.states.push(edit.body);
        Ok(())
    }

    /// Drop the last edit (its operand is kept exactly).
    pub fn undo(&mut self) -> Option<NativeEdit> {
        let edit = self.edits.pop()?;
        self.states.pop();
        Some(edit)
    }

    /// Replace the operation of edit `k` and replay the later edits.
    pub fn replace(&mut self, k: usize, operation: EdgeOperation) -> Result<()> {
        let mut list: Vec<(NativeCapSelection, EdgeOperation)> = self.requests();
        let slot = list.get_mut(k).ok_or("native_history_unknown_edit")?;
        slot.1 = operation;
        self.replay(k, &list[k..])
    }

    /// Remove edit `k` and replay the later edits.
    pub fn remove(&mut self, k: usize) -> Result<()> {
        if k >= self.edits.len() {
            return Err("native_history_unknown_edit");
        }
        let list = self.requests();
        self.replay(k, &list[k + 1..])
    }

    fn requests(&self) -> Vec<(NativeCapSelection, EdgeOperation)> {
        self.edits
            .iter()
            .map(|e| (e.selection.clone(), e.operation))
            .collect()
    }

    /// Replace edits `k..` by `list`, applied from the state before `k`;
    /// all or nothing.
    fn replay(&mut self, k: usize, list: &[(NativeCapSelection, EdgeOperation)]) -> Result<()> {
        let mut states = vec![self.states[k].clone()];
        let mut edits = Vec::with_capacity(list.len());
        for (selection, operation) in list {
            let edit = edit_cap(states.last().expect("state"), selection, *operation)?;
            edits.push(NativeEdit {
                selection: selection.clone(),
                operation: *operation,
                changed: edit.changed,
            });
            states.push(edit.body);
        }
        self.edits.truncate(k);
        self.edits.extend(edits);
        self.states.truncate(k);
        self.states.extend(states);
        Ok(())
    }
}
