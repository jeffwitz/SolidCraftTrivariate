//! Coupled parent trace transfer for a planar blind-pocket termination.

mod cap;
mod topology;

use super::*;
use crate::{
    json,
    nurbs_body::{DesignBoundaryRegion, EmbeddedDesignEdge, FoldSegment},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
};

struct CoupledFaces {
    floor: DesignBoundaryRegion,
    fold_links: Vec<(usize, bool, String)>,
    support_links: Vec<(usize, bool, String, String)>,
}

fn operation_id(edge: &EmbeddedDesignEdge) -> Result<String> {
    let parse = |face: &str| -> Option<String> {
        json::parse(face)
            .ok()?
            .items()
            .ok()?
            .first()?
            .text()
            .ok()
            .map(str::to_owned)
    };
    let first = parse(&edge.adjacent_design_faces[0]);
    let second = parse(&edge.adjacent_design_faces[1]);
    match (first, second) {
        (Some(a), Some(b)) if a == b => Ok(a),
        _ => Err(error(
            RefusalCode::LineageUnavailable,
            "selected edge does not carry one operation lineage",
        )),
    }
}

pub(super) fn has_floor_lineage(body: &NurbsBody, edge: &EmbeddedDesignEdge) -> bool {
    operation_id(edge).is_ok_and(|operation| {
        body.boundary_regions.iter().any(|face| {
            face.lineage.field("operation_id").and_then(Json::text) == Ok(operation.as_str())
                && face.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
        })
    })
}

fn other_region<'a>(link: &'a VolumeInterface, parent: &str) -> Option<&'a BoundaryRegion> {
    if link.first.parent_id == parent {
        Some(&link.second)
    } else if link.second.parent_id == parent {
        Some(&link.first)
    } else {
        None
    }
}

fn resolve_faces(
    body: &NurbsBody,
    edge: &EmbeddedDesignEdge,
    fold: &FoldSegment,
) -> Result<CoupledFaces> {
    let operation = operation_id(edge)?;
    let floors = body
        .boundary_regions
        .iter()
        .filter(|face| {
            face.lineage.field("operation_id").and_then(Json::text) == Ok(operation.as_str())
                && face.lineage.field("role").and_then(Json::text) == Ok("pocket_floor")
        })
        .cloned()
        .collect::<Vec<_>>();
    if floors.len() != 1 {
        return Err(error(
            RefusalCode::LineageUnavailable,
            "pocket termination requires one unambiguous semantic floor region",
        ));
    }
    let floor_parent = floors[0].region.parent_id.clone();
    let mut candidates = Vec::new();
    for upper in [false, true] {
        let fold_links = body
            .interfaces
            .iter()
            .enumerate()
            .filter_map(|(index, link)| {
                let fold_side = [&link.first, &link.second].into_iter().find(|side| {
                    side.parent_id == fold.parent_id
                        && side.axis == fold.axial_axis
                        && side.upper == upper
                })?;
                let support = other_region(link, &fold_side.parent_id)?;
                (support.parent_id != floor_parent).then_some((
                    index,
                    link.first.parent_id == fold.parent_id,
                    support.parent_id.clone(),
                ))
            })
            .collect::<Vec<_>>();
        let supports = fold_links
            .iter()
            .map(|(_, _, support)| support.clone())
            .collect::<BTreeSet<_>>();
        if supports.len() != 2 || fold_links.len() != 2 {
            continue;
        }
        let mut support_links = Vec::new();
        let mut complete = true;
        for support in &supports {
            let links = body
                .interfaces
                .iter()
                .enumerate()
                .filter_map(|(index, link)| {
                    let support_is_first = link.first.parent_id == *support;
                    let floor = other_region(link, support)?;
                    (floor.parent_id == floor_parent).then_some((
                        index,
                        support_is_first,
                        support.clone(),
                        floor_parent.clone(),
                    ))
                })
                .collect::<Vec<_>>();
            if links.len() != 1 {
                complete = false;
                break;
            }
            support_links.extend(links);
        }
        if complete && support_links.len() == 2 {
            candidates.push(CoupledFaces {
                floor: floors[0].clone(),
                fold_links,
                support_links,
            });
        }
    }
    if candidates.len() != 1 {
        return Err(error(
            RefusalCode::InteractionWithFeature,
            "fold has no unique two-support connection to its semantic pocket floor",
        ));
    }
    Ok(candidates.remove(0))
}

fn full_floor_face(
    body: &NurbsBody,
    floor: &DesignBoundaryRegion,
    axial_axis: usize,
    axial_direction: &[crate::exact::bezier::Q; 3],
) -> Result<crate::exact::bezier::Q> {
    let region = &floor.region;
    if region.axis != axial_axis {
        return Err(error(
            RefusalCode::UnsupportedEdgeClass,
            "pocket floor is not normal to the selected extrusion direction",
        ));
    }
    let parent = body
        .parent(&region.parent_id)
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    let tangents = match region.axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    };
    let domain = parent
        .domain()
        .map_err(|e| error(RefusalCode::OperandNotNative, format!("{e:?}")))?;
    if tangents
        .iter()
        .enumerate()
        .any(|(i, axis)| region.domain[i] != domain[*axis])
    {
        return Err(error(
            RefusalCode::UnsupportedEdgeClass,
            "partial semantic floor regions are not yet qualified",
        ));
    }
    let fixed = if region.upper {
        parent.shape[region.axis] - 1
    } else {
        0
    };
    let mut plane: Option<crate::exact::bezier::Q> = None;
    for (index, control) in parent.controls.iter().enumerate() {
        let mut indices = [0; 3];
        let mut remainder = index;
        for axis in (0..3).rev() {
            indices[axis] = remainder % parent.shape[axis];
            remainder /= parent.shape[axis];
        }
        if indices[region.axis] != fixed {
            continue;
        }
        let weight = crate::exact::bezier::Q::from_integer(control[3].into());
        let value = (0..3)
            .map(|axis| {
                crate::exact::bezier::Q::from_integer(control[axis].into()) * &axial_direction[axis]
            })
            .sum::<crate::exact::bezier::Q>()
            / weight;
        if plane.as_ref().is_some_and(|prior| prior != &value) {
            return Err(error(
                RefusalCode::InteractionWithFeature,
                "transferred semantic floor is not planar in the extrusion coordinate",
            ));
        }
        plane = Some(value);
    }
    plane.ok_or_else(|| {
        error(
            RefusalCode::LineageUnavailable,
            "semantic floor face has no terminal controls",
        )
    })
}

fn is_floor_plane_side(
    body: &NurbsBody,
    region: &BoundaryRegion,
    frame: &cap::SectionFrame,
) -> Result<bool> {
    let parent = body
        .parent(&region.parent_id)
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    let fixed = if region.upper {
        parent.shape[region.axis] - 1
    } else {
        0
    };
    for (index, control) in parent.controls.iter().enumerate() {
        let mut indices = [0; 3];
        let mut remainder = index;
        for axis in (0..3).rev() {
            indices[axis] = remainder % parent.shape[axis];
            remainder /= parent.shape[axis];
        }
        if indices[region.axis] == fixed {
            let value = (0..3)
                .map(|axis| {
                    crate::exact::bezier::Q::from_integer(control[axis].into())
                        * &frame.axes[2][axis]
                })
                .sum::<crate::exact::bezier::Q>()
                / crate::exact::bezier::Q::from_integer(control[3].into());
            if value != frame.axial_value {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn certify_lower_coverage(
    source: &NurbsBody,
    candidate: &NurbsBody,
    lower_ids: &BTreeSet<String>,
    frame: &cap::SectionFrame,
) -> Result<()> {
    let source_regions = source
        .boundary_regions
        .iter()
        .filter(|face| lower_ids.contains(&face.region.parent_id))
        .collect::<Vec<_>>();
    let candidate_regions = candidate
        .boundary_regions
        .iter()
        .filter(|face| lower_ids.contains(&face.region.parent_id))
        .collect::<Vec<_>>();
    if source_regions != candidate_regions {
        return Err(error(
            RefusalCode::LineageUnavailable,
            "coupled lower-parent design-face lineage changed",
        ));
    }
    let identity = crate::incidence::Orientation {
        swap: false,
        flip_first: false,
        flip_second: false,
    };
    for face in source_regions {
        if is_floor_plane_side(source, &face.region, frame)? {
            continue;
        }
        let same = VolumeInterface {
            first: face.region.clone(),
            second: face.region.clone(),
            orientation: identity,
        };
        same.compare(
            source
                .parent(&face.region.parent_id)
                .map_err(|e| error(RefusalCode::OperandNotNative, e))?,
            candidate
                .parent(&face.region.parent_id)
                .map_err(|e| error(RefusalCode::OperandNotNative, e))?,
        )
        .map_err(|e| {
            error(
                RefusalCode::InteractionWithFeature,
                format!("lower external semantic face changed: {e:?}"),
            )
        })?;
    }
    if source.interfaces != candidate.interfaces {
        return Err(error(
            RefusalCode::InteractionWithFeature,
            "coupled construction changed interface topology",
        ));
    }
    for link in &source.interfaces {
        let first_lower = lower_ids.contains(&link.first.parent_id);
        let second_lower = lower_ids.contains(&link.second.parent_id);
        if first_lower == second_lower
            || (is_floor_plane_side(source, &link.first, frame)?
                && is_floor_plane_side(source, &link.second, frame)?)
        {
            continue;
        }
        for body in [source, candidate] {
            link.compare(
                body.parent(&link.first.parent_id)
                    .map_err(|e| error(RefusalCode::OperandNotNative, e))?,
                body.parent(&link.second.parent_id)
                    .map_err(|e| error(RefusalCode::OperandNotNative, e))?,
            )
            .map_err(|e| {
                error(
                    RefusalCode::InteractionWithFeature,
                    format!("lower cross-boundary interface is invalid: {e:?}"),
                )
            })?;
        }
    }
    topology::certify_polygonal_three_ball(source, lower_ids)
        .and_then(|_| topology::certify_polygonal_three_ball(candidate, lower_ids))
        .map_err(|message| error(RefusalCode::CertificateIndeterminate, message))
}

pub(super) fn couple_floor_traces(
    baseline: &NurbsBody,
    candidate: &mut NurbsBody,
    edge: &EmbeddedDesignEdge,
    folds: &[EditedFold],
) -> Result<BTreeSet<String>> {
    if edge.segments.len() != 1 || folds.len() != 1 {
        return Err(error(
            RefusalCode::JunctionUnsupported {
                kind: JunctionKind::UnsupportedCreaseCount,
            },
            "coupled pocket-floor editing currently requires one fold parent",
        ));
    }
    let fold = &edge.segments[0];
    let mapping = resolve_faces(baseline, edge, fold)?;
    let edit = &folds[0];
    let edited = &edit.parent;
    let axial_direction = edit
        .sweep
        .each_ref()
        .map(|component| component / &edit.edge_height);
    let floor_value = full_floor_face(baseline, &mapping.floor, fold.axial_axis, &axial_direction)?;
    let frame = cap::SectionFrame {
        axes: [
            edit.metric_basis[0].clone(),
            edit.metric_basis[1].clone(),
            axial_direction,
        ],
        axial_value: floor_value.clone(),
    };
    let mut modified = BTreeSet::from([
        fold.parent_id.clone(),
        mapping.floor.region.parent_id.clone(),
    ]);
    let mut lower_ids = mapping
        .support_links
        .iter()
        .map(|(_, _, support_id, _)| support_id.clone())
        .collect::<BTreeSet<_>>();
    lower_ids.insert(mapping.floor.region.parent_id.clone());
    for (link_index, source_is_first, support_id) in &mapping.fold_links {
        let link = &baseline.interfaces[*link_index];
        let support = candidate
            .parent(support_id)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let transferred =
            trace_transfer::copy_face_trace(baseline, link, *source_is_first, edited, support)
                .map_err(|message| error(RefusalCode::InteractionWithFeature, message))?;
        replace_parent(candidate, support_id, transferred)?;
        modified.insert(support_id.clone());
    }
    for (link_index, support_is_first, support_id, floor_id) in &mapping.support_links {
        let link = &baseline.interfaces[*link_index];
        let support = candidate
            .parent(support_id)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let floor = candidate
            .parent(floor_id)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let transferred =
            trace_transfer::copy_face_trace(baseline, link, *support_is_first, support, floor)
                .map_err(|message| error(RefusalCode::InteractionWithFeature, message))?;
        replace_parent(candidate, floor_id, transferred)?;
    }
    if full_floor_face(candidate, &mapping.floor, fold.axial_axis, &frame.axes[2])? != floor_value {
        return Err(error(
            RefusalCode::InteractionWithFeature,
            "coupled pocket floor moved off its source plane",
        ));
    }
    let source_cap = cap::boundary(baseline, &frame)
        .map_err(|message| error(RefusalCode::InteractionWithFeature, message))?;
    let candidate_cap = cap::boundary(candidate, &frame)
        .map_err(|message| error(RefusalCode::InteractionWithFeature, message))?;
    cap::same_boundary(&source_cap, &candidate_cap)
        .map_err(|message| error(RefusalCode::InteractionWithFeature, message))?;
    certify_lower_coverage(baseline, candidate, &lower_ids, &frame)?;
    Ok(modified)
}

pub(super) fn certify_coupled_parents(
    body: &NurbsBody,
    ids: &BTreeSet<String>,
) -> Result<BTreeMap<String, Vec<SingularSetRecord>>> {
    let mut singular_sets = BTreeMap::new();
    for parent in body
        .parents
        .iter()
        .filter(|parent| ids.contains(&parent.id))
    {
        let cells = parent
            .extract_bezier()
            .map_err(|e| error(RefusalCode::CertificateIndeterminate, format!("{e:?}")))?;
        for cell in cells {
            let certificate =
                crate::geometric_orientation_certificate::certify_geometric_orientation(
                    cell.block.degrees,
                    &cell.block.controls,
                );
            if certificate.orientation
                != crate::geometric_orientation_certificate::InteriorOrientation::Positive
            {
                return Err(error(
                    RefusalCode::CertificateIndeterminate,
                    format!(
                        "coupled pocket parent {} has unproved interior orientation on {:?}: {:?}",
                        parent.id, cell.domain, certificate
                    ),
                ));
            }
            let records = certificate
                .singular_boundary
                .iter()
                .map(|stratum| SingularSetRecord {
                    block_id: parent.id.clone(),
                    parameter_equation: format!(
                        "span {:?}: {}; vanishing order {}",
                        cell.domain,
                        stratum
                            .sides
                            .iter()
                            .map(|side| format!(
                                "{}={}",
                                ["u", "v", "w"][side.axis],
                                if side.upper { 1 } else { 0 }
                            ))
                            .collect::<Vec<_>>()
                            .join(" & "),
                        stratum.order
                    ),
                })
                .collect::<Vec<_>>();
            if !records.is_empty() {
                singular_sets
                    .entry(parent.id.clone())
                    .or_insert_with(Vec::new)
                    .extend(records);
            }
        }
    }
    Ok(singular_sets)
}

fn replace_parent(
    body: &mut NurbsBody,
    id: &str,
    parent: crate::nurbs_volume::NurbsVolume,
) -> Result<()> {
    let slot = body
        .parents
        .iter_mut()
        .find(|candidate| candidate.id == id)
        .ok_or_else(|| error(RefusalCode::OperandNotNative, "coupled parent disappeared"))?;
    *slot = parent;
    Ok(())
}
