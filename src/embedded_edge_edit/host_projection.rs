//! Map temporary export coedges back to their authoritative embedded crease.

use super::{audit_operand, error, key, semantics::face_name, EdgeKey, Result};
use crate::{
    boundary_shell::BoundaryShell,
    edge_ops::RefusalCode,
    host_planar_faces::{self, PlanePresentation},
    json::Json,
    nurbs_body::{codec, FoldSegment, NurbsBody},
    nurbs_interface::BoundaryRegion,
};
use std::collections::BTreeMap;

pub struct HostProjection {
    shell: BoundaryShell,
    planes: BTreeMap<usize, PlanePresentation>,
    pub edge_targets: Vec<Option<EdgeKey>>,
}

struct Face<'a> {
    region: BoundaryRegion,
    lineage: &'a Json,
}

impl HostProjection {
    /// Replay the operand and project only the persisted folded-edge lineage.
    /// Ordinals belong to this particular shell and cannot be saved as IDs.
    pub fn from_operand(model: &Json) -> Result<Self> {
        let body = audit_operand(model)?;
        let (mut shell, view) = body.boundary_view().map_err(projection_failure)?;
        let faces = view_faces(&view)?;
        let mut uses = vec![Vec::new(); shell.edges.len()];
        let mut owners = Vec::with_capacity(shell.faces.len());
        for face in &shell.faces {
            let source = faces
                .get(&(face.block.as_str(), face.side.as_str()))
                .ok_or_else(|| projection_failure("shell patch has no parent region"))?;
            owners.push(face_name(source.lineage).ok());
            for &(edge, _) in &face.loop_edges {
                uses[edge].push(source);
            }
        }
        let lip = super::history::lip_key(model);
        let edge_targets = uses
            .into_iter()
            .map(|pair| match pair.as_slice() {
                [first, second] => {
                    if let Some((pair, piece)) = lip.as_ref() {
                        let chain = format!("{}|{}|piece:{}", pair[0], pair[1], piece);
                        for (treatment, original) in [(first, second), (second, first)] {
                            if treatment.lineage.field("role").and_then(Json::text)
                                == Ok("treatment")
                                && treatment
                                    .lineage
                                    .field("sketch_entity_id")
                                    .and_then(Json::text)
                                    == Ok(chain.as_str())
                                && face_name(original.lineage)
                                    .is_ok_and(|name| pair.contains(&name))
                            {
                                return Ok(lip.clone());
                            }
                        }
                    }
                    target(&body, first, second)
                }
                _ => Err(projection_failure("export coedge has invalid incidence")),
            })
            .collect::<Result<_>>()?;
        let planes = host_planar_faces::group(&mut shell, &owners).map_err(projection_failure)?;
        Ok(Self {
            shell,
            planes,
            edge_targets,
        })
    }

    pub fn shell(&self) -> &BoundaryShell {
        &self.shell
    }

    pub fn incident_edges(&self, pair: [usize; 2]) -> Vec<usize> {
        let edges = |face: usize| {
            self.shell
                .faces
                .get(face)
                .into_iter()
                .flat_map(|face| face.loop_edges.iter())
                .chain(
                    self.planes
                        .get(&face)
                        .into_iter()
                        .flat_map(|plane| plane.holes.iter().flatten()),
                )
                .map(|&(edge, _)| edge)
                .collect::<std::collections::BTreeSet<_>>()
        };
        edges(pair[0])
            .intersection(&edges(pair[1]))
            .copied()
            .collect()
    }

    pub fn export_step(&self) -> Result<String> {
        crate::step_boundary::write_presentation(&self.shell, false, 0, &self.planes)
            .map_err(projection_failure)
    }
}

fn projection_failure(reason: impl Into<String>) -> super::RequestFailure {
    error(RefusalCode::LineageUnavailable, reason)
}

fn view_faces(view: &Json) -> Result<BTreeMap<(&str, &str), Face<'_>>> {
    let read = || {
        view.field("design_faces")?
            .items()?
            .iter()
            .map(|face| {
                Ok((
                    (face.field("block")?.text()?, face.field("side")?.text()?),
                    Face {
                        region: codec::parse_region(face.field("parent_region")?)?,
                        lineage: face.field("lineage")?,
                    },
                ))
            })
            .collect::<std::result::Result<_, &'static str>>()
    };
    read().map_err(projection_failure)
}

fn on_fold(region: &BoundaryRegion, fold: &FoldSegment) -> bool {
    region.parent_id == fold.parent_id
        && region.axis == fold.outer_axis
        && region.upper == fold.outer_upper
}

fn target(body: &NurbsBody, first: &Face<'_>, second: &Face<'_>) -> Result<Option<EdgeKey>> {
    if first.lineage == second.lineage || first.region.parent_id != second.region.parent_id {
        return Ok(None);
    }
    let mut keys = body.embedded_edges.iter().filter(|edge| {
        edge.segments
            .iter()
            .any(|fold| on_fold(&first.region, fold) && on_fold(&second.region, fold))
    });
    let Some(edge) = keys.next() else {
        return Ok(None);
    };
    if keys.next().is_some() {
        return Err(projection_failure(
            "fold has ambiguous embedded edge ownership",
        ));
    }
    let role = |face: &Face<'_>| face.lineage.field("role").and_then(Json::text) == Ok("treatment");
    let pair = [face_name(first.lineage)?, face_name(second.lineage)?];
    let edge_key = key(&edge.adjacent_design_faces, edge.piece_index);
    let sharp = key(&pair, edge.piece_index) == edge_key;
    let contact = role(first) != role(second)
        && edge
            .adjacent_design_faces
            .contains(if role(first) { &pair[1] } else { &pair[0] });
    Ok((sharp || contact).then_some(edge_key))
}
