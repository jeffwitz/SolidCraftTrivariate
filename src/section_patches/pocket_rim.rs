//! Native treatment of a circular blind pocket's opening rim.
//!
//! The qualified cap editor works in a Cartesian XY section extruded along
//! +Z. This adapter maps a pocket body temporarily into the exact frame used
//! to construct it, delegates classification, construction and certification
//! to that editor, then maps only edited parents back. Untouched parents are
//! copied from the caller's body so their stored controls remain byte-exact.

use super::native_cap::{edit_cap, NativeCapEdit, NativeCapSelection};
use super::through_cut::{
    localize_pocket_volume, validate_pocket_frame, worldize_pocket_volume, PocketFrame,
};
use crate::edge_ops::EdgeOperation;
use crate::json::Json;
use crate::nurbs_body::NurbsBody;
use std::collections::BTreeSet;

type Result<T> = std::result::Result<T, &'static str>;

/// Fillet or chamfer the opening rim of a circular blind pocket.
///
/// `frame` must be the same exact right-handed frame used to construct the
/// pocket. The selected `wall_feature` must identify its `blind_wall` regions
/// and `upper` must select the cap where that wall reaches the stock surface.
/// The treatment's vertical extent must remain strictly above the pocket
/// floor. All other parents and the floor remain byte-identical.
pub fn edit_blind_pocket_opening_rim(
    body: &NurbsBody,
    selection: &NativeCapSelection,
    frame: &PocketFrame,
    operation: EdgeOperation,
) -> Result<NativeCapEdit> {
    validate_pocket_frame(frame)?;
    body.validate_structure()
        .map_err(|_| "blind_pocket_rim_input_invalid")?;
    if !body.boundary_regions.iter().any(|region| {
        region.feature == selection.wall_feature
            && region
                .lineage
                .field("role")
                .and_then(Json::text)
                .is_ok_and(|role| role == "blind_wall")
    }) {
        return Err("blind_pocket_rim_selection_not_blind_wall");
    }

    let mut local = body.clone();
    for parent in &mut local.parents {
        *parent = localize_pocket_volume(parent, frame)?;
    }
    local
        .validate_structure()
        .map_err(|_| "blind_pocket_rim_local_body_invalid")?;

    let edit = edit_cap(&local, selection, operation)?;
    let changed = edit.changed.iter().cloned().collect::<BTreeSet<_>>();
    let mut out = body.clone();
    for parent in &mut out.parents {
        if !changed.contains(&parent.id) {
            continue;
        }
        let candidate = edit
            .body
            .parents
            .iter()
            .find(|candidate| candidate.id == parent.id)
            .ok_or("blind_pocket_rim_changed_parent_missing")?;
        *parent = worldize_pocket_volume(candidate, frame)?;
    }
    out.boundary_regions = edit.body.boundary_regions;
    out.validate_structure()
        .map_err(|_| "blind_pocket_rim_result_invalid")?;
    out.validate_interface_orientation()
        .map_err(|_| "blind_pocket_rim_interface_orientation_invalid")?;

    Ok(NativeCapEdit {
        body: out,
        changed: edit.changed,
        protected_interfaces: edit.protected_interfaces,
        certified_cells: edit.certified_cells,
    })
}
