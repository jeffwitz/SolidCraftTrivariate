//! Selection adapters from user-visible faces, edges and points to kernel
//! design-edge chains on an audited trivariate boundary.

use crate::{
    boundary_shell::BoundaryShell,
    edge_treatment_plan::{resolve_edge_selection, EdgeSelection, EdgeTreatmentSelectionPlan},
};

/// Resolve a topological selection on a serialized trivariate model.
///
/// The model is audited before its boundary shell is assembled. Face
/// selections expand to design-face boundary chains, edge selections expand
/// along compatible valence-two subdivisions, and point selections require an
/// exact boundary vertex. The result is a geometric operation plan only; a
/// fillet/chamfer constructor must still admit its geometry and junctions.
pub fn resolve_model_selection(
    model: &crate::json::Json,
    selection: EdgeSelection,
) -> Result<EdgeTreatmentSelectionPlan, &'static str> {
    let shell = crate::boundary_shell::boundary_shell(model)?;
    resolve_edge_selection(&shell, selection)
}

/// Expose the explicit shell-level form when a caller already audited and
/// constructed the boundary shell.
pub fn resolve_shell_selection(
    shell: &BoundaryShell,
    selection: EdgeSelection,
) -> Result<EdgeTreatmentSelectionPlan, &'static str> {
    resolve_edge_selection(shell, selection)
}
