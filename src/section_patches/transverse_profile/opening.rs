//! Repartition a synchronized sweep before treating its entry loop.
//! The front slab stops strictly before the through cut. A prior complete
//! exterior treatment is replayed on the new traces, in world coordinates.
use super::super::{
    caps::sizes,
    native_cap::{edit_cap, turn_cap, NativeCapSelection},
    TransverseProfileRequest,
};
use super::*;
use crate::edge_ops::EdgeOperation;
use std::collections::BTreeSet;

const BAD: &str = "transverse_opening_unsupported_partition";

pub(in crate::section_patches) fn apply<const BALANCED: bool>(
    section: &SectionHistory,
    p: &TransverseProfileRequest,
    prior: &[NativeOperation],
    selection: &NativeCapSelection,
    op: EdgeOperation,
) -> Result<NurbsBody> {
    if !selection.upper
        || !section.steps().is_empty()
        || !section.caps().is_empty()
        || p.frame.y_axis[2] != Q::one()
    {
        return Err(BAD);
    }
    // Never approximate an unrelated section that originally used a separator.
    if !matches!(
        super::perforated::stock_split(section, &p.entry_face_identity, &p.frame, &p.depth),
        Err("lateral_section_no_certified_separator")
    ) {
        return Err(BAD);
    }
    let mut width = sizes(op)?[1].clone();
    let outer = match prior {
        [] => None,
        [NativeOperation::CapTreatment {
            selection: s,
            operation,
            entities,
        }] if s.wall_feature.starts_with("outer/") && entities.is_empty() => {
            let [a, b] = sizes(*operation)?;
            width = width.max(a).max(b.clone());
            Some((s, *operation, b))
        }
        _ => return Err(BAD),
    };
    let width = &width + &width;
    let mut state = super::synchronized::cut::<true, BALANCED>(
        section,
        &p.entry_face_identity,
        &p.frame,
        &p.depth,
        &p.profile,
        Some(&width),
    )?;
    let ids = state
        .boundary_regions
        .iter()
        .filter(|r| {
            r.region.axis == 2
                && r.region.upper
                && super::identity(r).as_deref() == Ok(p.entry_face_identity.as_str())
        })
        .map(|r| r.region.parent_id.clone())
        .collect::<BTreeSet<_>>();
    if ids.is_empty() {
        return Err(BAD);
    }
    if let Some((s, operation, b)) = outer {
        state = super::end_band::edit(&state, s.upper, &b, |band| {
            Ok(edit_cap(band, s, operation)?.body)
        })?;
    }
    let local_state = local(&state, &p.frame)?;
    let mut result = edit_layer(local_state, &ids, selection, op)?;
    world(&mut result, &p.frame)?;
    Ok(result)
}

fn edit_layer(
    mut state: NurbsBody,
    ids: &BTreeSet<String>,
    selection: &NativeCapSelection,
    op: EdgeOperation,
) -> Result<NurbsBody> {
    let mut slab = state.clone();
    slab.parents.retain(|p| ids.contains(&p.id));
    slab.boundary_regions
        .retain(|r| ids.contains(&r.region.parent_id));
    let inside = |i: &crate::nurbs_interface::VolumeInterface| {
        ids.contains(&i.first.parent_id) && ids.contains(&i.second.parent_id)
    };
    slab.interfaces.retain(inside);
    let mut ports = vec![];
    for i in &state.interfaces {
        if inside(i) {
            continue;
        }
        for r in [&i.first, &i.second] {
            if ids.contains(&r.parent_id) {
                if r.axis == 0 || (r.axis == 2 && r.upper) {
                    return Err(BAD);
                }
                ports.push(r.clone());
                slab.boundary_regions.push(DesignBoundaryRegion {
                    region: r.clone(),
                    feature: "transition".into(),
                    lineage: object([("role", Json::String("lateral".into()))]),
                    metadata: object([]),
                });
            }
        }
    }
    slab.validate_structure()?;
    let mut edited = turn_cap(&slab, selection, op)?.body;
    edited
        .boundary_regions
        .retain(|r| !ports.contains(&r.region));
    state.parents.retain(|p| !ids.contains(&p.id));
    state
        .boundary_regions
        .retain(|r| !ids.contains(&r.region.parent_id));
    state.interfaces.retain(|i| !inside(i));
    state.parents.append(&mut edited.parents);
    state.interfaces.append(&mut edited.interfaces);
    state.boundary_regions.append(&mut edited.boundary_regions);
    state.validate_structure()?;
    state.validate_interface_orientation()?;
    Ok(state)
}
