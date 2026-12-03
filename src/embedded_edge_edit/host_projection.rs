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
use std::collections::{BTreeMap, BTreeSet};

pub struct HostProjection {
    shell: BoundaryShell,
    planes: BTreeMap<usize, PlanePresentation>,
    treatment_junctions: BTreeSet<usize>,
    cap_perimeters: BTreeMap<(String, bool), BTreeMap<usize, String>>,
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
        Self::from_verified_body(model, &body)
    }

    pub(super) fn from_verified_body(model: &Json, body: &NurbsBody) -> Result<Self> {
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
        let lips = super::history::lip_keys(model);
        let mut sharp = BTreeMap::<([String; 2], bool), Vec<usize>>::new();
        let mut treatment_junctions = BTreeSet::new();
        let mut cap_perimeters = BTreeMap::<(String, bool), BTreeMap<usize, String>>::new();
        let recorded_walls = perimeter_walls(model);
        let mut edge_targets = Vec::with_capacity(uses.len());
        for (index, incident) in uses.iter().enumerate() {
            let [first, second] = incident.as_slice() else {
                return Err(projection_failure("export coedge has invalid incidence"));
            };
            if first.lineage != second.lineage
                && [first, second]
                    .iter()
                    .all(|face| face.lineage.field("role").and_then(Json::text) == Ok("treatment"))
            {
                treatment_junctions.insert(index);
            }
            let mut selected = None;
            if !lips.is_empty() {
                selected = lip_contact(&lips, first, second)?;
            }
            if let Some((mut pair, closed)) = sharp_cap_edge(first, second)? {
                if !closed {
                    cap_perimeters
                        .entry((pair[0].clone(), true))
                        .or_default()
                        .insert(index, pair[1].clone());
                }
                if !recorded_walls.is_empty() || !lips.is_empty() {
                    pair.sort();
                    sharp.entry((pair, closed)).or_default().push(index);
                }
            }
            for (treatment, original) in [(first, second), (second, first)] {
                if treatment.lineage.field("role").and_then(Json::text) != Ok("treatment") {
                    continue;
                }
                let Some((cap, wall)) = treatment
                    .lineage
                    .field("sketch_entity_id")
                    .and_then(Json::text)
                    .ok()
                    .and_then(|chain| recorded_walls.get(chain))
                else {
                    continue;
                };
                let owner = face_name(original.lineage)?;
                if owner == *cap || owner == *wall {
                    cap_perimeters
                        .entry((cap.clone(), owner == *cap))
                        .or_default()
                        .insert(index, wall.clone());
                }
            }
            edge_targets.push(match selected {
                Some(key) => Some(key),
                None => target(body, first, second)?,
            });
        }
        // Piece zero requires a single connected design chain.
        for ((pair, closed), indices) in sharp {
            let mut valence = BTreeMap::new();
            for &index in &indices {
                for vertex in shell.edges[index].vertices {
                    *valence.entry(vertex).or_insert(0usize) += 1;
                }
            }
            let ends = valence.values().filter(|&&n| n == 1).count();
            if valence.values().any(|&n| n > 2) || ends != if closed { 0 } else { 2 } {
                continue;
            }
            if !closed
                && !crate::edge_ops::curves::share_supporting_line(
                    &indices
                        .iter()
                        .flat_map(|&i| shell.edges[i].controls.iter().map(|p| p.map(i128::from)))
                        .collect::<Vec<_>>(),
                )
            {
                continue;
            }
            let edges = indices
                .iter()
                .map(|&i| (i, crate::edge_ops::EdgeClass::C))
                .collect();
            if let Ok(chain) = crate::edge_ops::request::chain(&shell, pair, edges) {
                for index in indices {
                    edge_targets[index] =
                        Some((chain.adjacent_design_faces.clone(), chain.piece_index));
                }
            }
        }
        let planes = host_planar_faces::group(&mut shell, &owners).map_err(projection_failure)?;
        Ok(Self {
            shell,
            planes,
            treatment_junctions,
            cap_perimeters,
            edge_targets,
        })
    }

    /// Identify a complete cap perimeter from the exact coedges of the current
    /// verified projection. Grouping presentation faces leaves coedge indices intact.
    pub fn outer_cap_perimeter(
        &self,
        selected: &BTreeSet<usize>,
    ) -> Option<crate::edge_ops::SelectionTarget> {
        let ((cap, _), edges) = self
            .cap_perimeters
            .iter()
            .find(|(_, edges)| edges.keys().eq(selected.iter()))?;
        let walls: BTreeSet<_> = edges.values().cloned().collect();
        Some(crate::edge_ops::SelectionTarget::OuterCapEdges {
            design_face: cap.clone(),
            lateral_faces: walls.into_iter().collect::<Vec<_>>().try_into().ok()?,
        })
    }

    pub fn joins_distinct_treatments(&self, edge: usize) -> bool {
        self.treatment_junctions.contains(&edge)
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

// The four recorded cap/wall creases identify the two contact loops after
// treatment. Match the complete cap-side or wall-side loop independently.
fn perimeter_walls(model: &Json) -> BTreeMap<String, (String, String)> {
    let mut walls = BTreeMap::new();
    for record in model
        .field("operations")
        .and_then(Json::items)
        .unwrap_or_default()
    {
        let Ok(request) = crate::edge_ops::history::decode_treat_edges_v1(&Json::Null, record)
        else {
            continue;
        };
        if let crate::edge_ops::SelectionTarget::OuterCapEdges {
            design_face,
            lateral_faces,
        } = request.selection.target
        {
            for wall in lateral_faces {
                let mut pair = [&design_face, &wall];
                pair.sort();
                let id = format!("{}|{}|piece:0", pair[0], pair[1]);
                walls.insert(id, (design_face.clone(), wall));
            }
        }
    }
    walls
}

fn sharp_cap_edge(first: &Face<'_>, second: &Face<'_>) -> Result<Option<([String; 2], bool)>> {
    for (cap, wall) in [(first, second), (second, first)] {
        if matches!(
            cap.lineage.field("role").and_then(Json::text),
            Ok("cap_start" | "cap_end")
        ) {
            let closed = match wall.lineage.field("role").and_then(Json::text) {
                Ok("through_wall") => true,
                Ok("lateral") => false,
                _ => continue,
            };
            return Ok(Some((
                [face_name(cap.lineage)?, face_name(wall.lineage)?],
                closed,
            )));
        }
    }
    Ok(None)
}

fn lip_contact(lips: &[EdgeKey], first: &Face<'_>, second: &Face<'_>) -> Result<Option<EdgeKey>> {
    for (treatment, original) in [(first, second), (second, first)] {
        if treatment.lineage.field("role").and_then(Json::text) != Ok("treatment") {
            continue;
        }
        let entity = treatment
            .lineage
            .field("sketch_entity_id")
            .and_then(Json::text);
        for (pair, piece) in lips {
            let chain = format!("{}|{}|piece:{}", pair[0], pair[1], piece);
            if entity == Ok(chain.as_str()) && pair.contains(&face_name(original.lineage)?) {
                return Ok(Some((pair.clone(), *piece)));
            }
        }
    }
    Ok(None)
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
