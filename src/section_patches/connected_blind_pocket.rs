//! Circular blind pockets in one untreated parent of a connected body.
//!
//! This adapter delegates all geometric construction to `blind_pocket` on an
//! isolated view of the selected parent. Lateral interfaces are represented
//! temporarily as design boundaries, then remapped bijectively to the ring
//! parents created by the existing constructor. Opposite-cap interfaces and
//! embedded edges on the target parent are refused in this first scope.

use crate::json::{object, Json};
use crate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use crate::nurbs_interface::BoundaryRegion;
use crate::section_patches::{blind_pocket, BlindPocketEdit, CircularBlindPocket, PocketFrame};

type Result<T> = std::result::Result<T, &'static str>;

const PLACEHOLDER_PREFIX: &str = "connected-blind-interface/";

#[derive(Clone, Debug)]
pub(super) struct InterfacePlaceholder {
    pub(super) interface_index: usize,
    pub(super) target_is_first: bool,
    pub(super) region: BoundaryRegion,
    pub(super) feature: String,
}

/// Construct a circular blind pocket in one untreated parent of a connected body.
///
/// The target must be an unmodified, single-span, degree-one quadrilateral
/// prism. All incident interfaces must be lateral and their target-side
/// regions must be representable exactly by the delegated constructor. The
/// target's cap faces must
/// remain complete design boundaries; cap interfaces, self-interfaces and
/// target parents with embedded design edges are refused. Other parents and
/// their interface-side parameter maps are preserved exactly. The returned
/// [`BlindPocketEdit`] reports the delegated compact or regular construction.
///
/// Refusals are returned as stable error codes. See
/// `docs/capabilities/connected-blind-pocket.md` for the admitted class and
/// current limitations.
pub fn blind_pocket_in_connected_body(
    body: &NurbsBody,
    target_parent_id: &str,
    pocket: &CircularBlindPocket,
    frame: &PocketFrame,
) -> Result<BlindPocketEdit> {
    validate_connected_target(body, target_parent_id)?;
    let target_index = body
        .parents
        .iter()
        .position(|parent| parent.id == target_parent_id)
        .ok_or("connected_blind_pocket_target_missing")?;
    let (isolated, placeholders) = isolated_target(body, target_index)?;
    let edit = blind_pocket(&isolated, pocket, frame)?;
    let replacements = remap_placeholders(&edit.body, &placeholders, &edit.created)?;
    merge_target_edit(body, target_index, &edit, &placeholders, &replacements)
}

fn validate_connected_target(body: &NurbsBody, target_parent_id: &str) -> Result<()> {
    body.validate_structure()
        .map_err(|_| "connected_blind_pocket_input_invalid")?;
    body.validate_interface_orientation()
        .map_err(|_| "connected_blind_pocket_input_orientation_invalid")?;
    let target = body
        .parent(target_parent_id)
        .map_err(|_| "connected_blind_pocket_target_missing")?;
    if body.parents.len() < 2
        || !body.interfaces.iter().any(|link| {
            link.first.parent_id == target_parent_id || link.second.parent_id == target_parent_id
        })
    {
        return Err("connected_blind_pocket_target_not_connected");
    }
    if body.interfaces.iter().any(|link| {
        (link.first.parent_id == target_parent_id && link.first.axis == 2)
            || (link.second.parent_id == target_parent_id && link.second.axis == 2)
    }) {
        return Err("connected_blind_pocket_opposite_cap_interface_unsupported");
    }
    if body.interfaces.iter().any(|link| {
        link.first.parent_id == target_parent_id && link.second.parent_id == target_parent_id
    }) {
        return Err("connected_blind_pocket_self_interface_unsupported");
    }
    if body.embedded_edges.iter().any(|edge| {
        edge.segments
            .iter()
            .any(|segment| segment.parent_id == target_parent_id)
    }) {
        return Err("connected_blind_pocket_target_has_embedded_edges");
    }
    if target.degrees != [1, 1, 1] || target.shape != [2, 2, 2] {
        return Err("connected_blind_pocket_target_not_single_span_prism");
    }
    Ok(())
}

pub(super) fn isolated_target(
    body: &NurbsBody,
    target_index: usize,
) -> Result<(NurbsBody, Vec<InterfacePlaceholder>)> {
    let target = &body.parents[target_index];
    let mut boundary_regions = body
        .boundary_regions
        .iter()
        .filter(|region| region.region.parent_id == target.id)
        .cloned()
        .collect::<Vec<_>>();
    let mut placeholders = Vec::new();
    for (interface_index, link) in body.interfaces.iter().enumerate() {
        let (target_is_first, region) = if link.first.parent_id == target.id {
            (true, &link.first)
        } else if link.second.parent_id == target.id {
            (false, &link.second)
        } else {
            continue;
        };
        if region.axis == 2 {
            return Err("connected_blind_pocket_opposite_cap_interface_unsupported");
        }
        let feature = placeholder_feature(body, target_index, interface_index);
        boundary_regions.push(DesignBoundaryRegion {
            region: region.clone(),
            feature: feature.clone(),
            lineage: Json::Null,
            metadata: object([]),
        });
        placeholders.push(InterfacePlaceholder {
            interface_index,
            target_is_first,
            region: region.clone(),
            feature,
        });
    }
    if placeholders.is_empty() {
        return Err("connected_blind_pocket_target_not_connected");
    }
    let isolated = NurbsBody {
        parents: vec![target.clone()],
        interfaces: Vec::new(),
        boundary_regions,
        embedded_edges: Vec::new(),
    };
    isolated
        .validate_structure()
        .map_err(|_| "connected_blind_pocket_target_boundary_incomplete")?;
    Ok((isolated, placeholders))
}

fn placeholder_feature(body: &NurbsBody, target_index: usize, interface_index: usize) -> String {
    let mut suffix = 0usize;
    loop {
        let feature = format!("{PLACEHOLDER_PREFIX}{target_index}/{interface_index}/{suffix}");
        if body
            .boundary_regions
            .iter()
            .all(|region| region.feature != feature)
        {
            return feature;
        }
        suffix += 1;
    }
}

fn remap_placeholders(
    edited: &NurbsBody,
    placeholders: &[InterfacePlaceholder],
    created_ids: &[String],
) -> Result<Vec<String>> {
    placeholders
        .iter()
        .map(|placeholder| {
            let matches = edited
                .boundary_regions
                .iter()
                .filter(|candidate| {
                    candidate.feature == placeholder.feature
                        && candidate.region.axis == placeholder.region.axis
                        && candidate.region.upper == placeholder.region.upper
                        && candidate.region.domain == placeholder.region.domain
                })
                .collect::<Vec<_>>();
            if matches.len() != 1 {
                return Err("connected_blind_pocket_interface_transfer_not_bijective");
            }
            let parent_id = &matches[0].region.parent_id;
            if !created_ids.contains(parent_id) {
                return Err("connected_blind_pocket_interface_transfer_not_bijective");
            }
            Ok(parent_id.clone())
        })
        .collect()
}

fn merge_target_edit(
    source: &NurbsBody,
    target_index: usize,
    edit: &BlindPocketEdit,
    placeholders: &[InterfacePlaceholder],
    replacement_parent_ids: &[String],
) -> Result<BlindPocketEdit> {
    if placeholders.len() != replacement_parent_ids.len() {
        return Err("connected_blind_pocket_interface_transfer_not_bijective");
    }
    let target_id = source.parents[target_index].id.as_str();
    if edit.body.parents.iter().any(|replacement| {
        source
            .parents
            .iter()
            .enumerate()
            .any(|(index, parent)| index != target_index && parent.id == replacement.id)
    }) {
        return Err("connected_blind_pocket_parent_identity_collision");
    }

    let mut parents = source.parents.clone();
    parents.splice(target_index..=target_index, edit.body.parents.clone());

    let mut boundary_regions = source
        .boundary_regions
        .iter()
        .filter(|region| region.region.parent_id != target_id)
        .cloned()
        .collect::<Vec<_>>();
    boundary_regions.extend(
        edit.body
            .boundary_regions
            .iter()
            .filter(|region| !is_placeholder(region, placeholders))
            .cloned(),
    );

    let mut interfaces = source.interfaces.clone();
    for (placeholder, replacement_id) in placeholders.iter().zip(replacement_parent_ids) {
        let link = interfaces
            .get_mut(placeholder.interface_index)
            .ok_or("connected_blind_pocket_interface_transfer_not_bijective")?;
        let target_region = if placeholder.target_is_first {
            &mut link.first
        } else {
            &mut link.second
        };
        if target_region.parent_id != target_id || target_region != &placeholder.region {
            return Err("connected_blind_pocket_interface_transfer_not_bijective");
        }
        target_region.parent_id = replacement_id.clone();
    }
    interfaces.extend(edit.body.interfaces.clone());

    let body = NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: source.embedded_edges.clone(),
    };
    body.validate_structure()
        .map_err(|_| "connected_blind_pocket_result_invalid")?;
    body.validate_interface_orientation()
        .map_err(|_| "connected_blind_pocket_result_orientation_invalid")?;
    Ok(BlindPocketEdit {
        body,
        replaced: edit.replaced.clone(),
        created: edit.created.clone(),
        certified_cells: edit.certified_cells,
        construction: edit.construction.clone(),
    })
}

fn is_placeholder(region: &DesignBoundaryRegion, placeholders: &[InterfacePlaceholder]) -> bool {
    placeholders.iter().any(|placeholder| {
        region.feature == placeholder.feature
            && region.region.axis == placeholder.region.axis
            && region.region.upper == placeholder.region.upper
            && region.region.domain == placeholder.region.domain
    })
}
