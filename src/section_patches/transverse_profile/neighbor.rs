//! Exact replacement of one rectangular stock parent while preserving its
//! adjacent parents and their original, potentially partial face domains.
use super::*;
use crate::{
    nurbs_body::geometry::{affine_overlap, contains, pieces},
    nurbs_interface::VolumeInterface,
    section_patches::connected_blind_pocket::{isolated_target, InterfacePlaceholder},
};

fn reconnect(
    new: &NurbsBody,
    source: &NurbsBody,
    placeholder: &InterfacePlaceholder,
) -> Result<Vec<VolumeInterface>> {
    let old = &source.interfaces[placeholder.interface_index];
    let far = if placeholder.target_is_first {
        &old.second
    } else {
        &old.first
    };
    let neighbor = source.parent(&far.parent_id)?;
    let dst = pieces(neighbor)?
        .into_iter()
        .filter(|p| contains(far, &p.region))
        .collect::<Vec<_>>();
    let mut joins = Vec::new();
    for r in new
        .boundary_regions
        .iter()
        .filter(|r| r.feature == placeholder.feature)
    {
        let near = new.parent(&r.region.parent_id)?;
        for p in pieces(near)?
            .into_iter()
            .filter(|p| contains(&r.region, &p.region))
        {
            for q in &dst {
                let Some(link) = affine_overlap(&p, q)? else {
                    continue;
                };
                if !contains(far, &link.second) {
                    return Err("crossing_replacement_neighbor_domain");
                }
                link.compare(near, neighbor)
                    .map_err(|_| "crossing_replacement_neighbor_trace")?;
                joins.push(link);
            }
        }
    }
    if joins.is_empty() {
        return Err("crossing_replacement_neighbor_not_covered");
    }
    Ok(joins)
}

pub(super) fn cut(
    before: &NurbsBody,
    stock: &NurbsBody,
    ops: &[NativeOperation],
    id: &str,
    entry: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
) -> Result<NurbsBody> {
    let [NativeOperation::BlindPocket { request }, ..] = ops else {
        return Err("crossing_connected_requires_prior_pocket");
    };
    // Resolve the actual support from the exact profile against all candidates,
    // as at creation of the pocket; a stored parent id alone is insufficient.
    let mut proof = NativeHistory::new(stock.clone())?;
    for op in ops {
        proof.push_operation(op.clone(), None)?;
    }
    if proof.body() != before {
        return Err("crossing_prior_body_history_mismatch");
    }
    let resolved = proof.edits()[0]
        .operation
        .blind_pocket()
        .ok_or("crossing_connected_prior_missing")?;
    let target = resolved
        .target_parent_hint
        .as_deref()
        .ok_or("crossing_connected_target_missing")?;
    if request
        .target_parent_hint
        .as_deref()
        .is_some_and(|id| id != target)
    {
        return Err("crossing_connected_target_changed");
    }
    let target_index = stock
        .parents
        .iter()
        .position(|p| p.id == target)
        .ok_or("crossing_connected_target_missing")?;
    let (iso, placeholders) = isolated_target(stock, target_index)?;
    if placeholders.is_empty() {
        return Err("crossing_connected_requires_interface");
    }
    box_bounds(&local(&iso, frame)?, entry)?;
    let mut local_hist = NativeHistory::new(iso.clone())?;
    for op in ops {
        local_hist.push_operation(op.clone(), None)?;
    }
    let mut replacement =
        super::crossing::build(local_hist.body(), &iso, ops, id, frame, depth, profile)?;
    let mut joins = Vec::new();
    for link in &placeholders {
        joins.extend(reconnect(&replacement, stock, link)?);
    }
    let untouched = stock
        .parents
        .iter()
        .filter(|p| p.id != target)
        .map(|p| p.id.as_str())
        .collect::<std::collections::BTreeSet<_>>();
    for p in stock
        .parents
        .iter()
        .filter(|p| untouched.contains(p.id.as_str()))
    {
        if before.parent(&p.id)? != p {
            return Err("crossing_connected_neighbor_changed_before_cut");
        }
        replacement.parents.push(p.clone());
    }
    replacement.interfaces.extend(
        before
            .interfaces
            .iter()
            .filter(|l| {
                untouched.contains(l.first.parent_id.as_str())
                    && untouched.contains(l.second.parent_id.as_str())
            })
            .cloned(),
    );
    replacement.interfaces.extend(joins);
    replacement
        .boundary_regions
        .retain(|r| !placeholders.iter().any(|link| link.feature == r.feature));
    replacement.boundary_regions.extend(
        before
            .boundary_regions
            .iter()
            .filter(|r| untouched.contains(r.region.parent_id.as_str()))
            .cloned(),
    );
    for edge in &before.embedded_edges {
        if !edge
            .segments
            .iter()
            .all(|e| untouched.contains(e.parent_id.as_str()))
        {
            return Err("crossing_affected_embedded_edge_unsupported");
        }
        replacement.embedded_edges.push(edge.clone());
    }
    replacement
        .validate_structure()
        .map_err(|_| "crossing_connected_interface_coverage")?;
    replacement
        .validate_interface_orientation()
        .map_err(|_| "crossing_connected_interface_orientation")?;
    Ok(replacement)
}
