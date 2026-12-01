//! Exact resolution of a semantic design-face pair to its block-edge spans.
//!
//! The current model lineage identifies design faces, not individual design
//! edges. Consequently a selected edge is resolved only when its unordered
//! pair of incident `LineageKey`s defines exactly one connected chain. If the
//! same pair occurs on multiple disconnected chains, the missing precondition
//! is a persistent edge/chain identity (or an owner-approved piece key); this
//! module refuses instead of using coordinates, block names, or shell order to
//! guess which chain was intended.

use crate::{
    boundary_shell::{BoundaryShell, ShellFace},
    bracket::BracketBlock,
    incidence::BlockSide,
    sketch_arrangement::{LineageKey, LineageRole},
};
use std::collections::{BTreeMap, BTreeSet};

/// Local refusal categories. These deliberately do not extend the frozen
/// public `RefusalCode`; callers may map them to the existing public codes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SelectionRefusal {
    InvalidSelection,
    LineageUnavailable,
    NoMatchingChain,
    AmbiguousChain,
    BranchingChain,
    InvalidIncidence,
    TraceMismatch,
}

impl SelectionRefusal {
    /// Human-readable explanation, including the missing identity contract.
    pub const fn explanation(self) -> &'static str {
        match self {
            Self::InvalidSelection => "a design edge must separate two distinct design faces",
            Self::LineageUnavailable => {
                "complete valid face lineage is required; no coordinate fallback is permitted"
            }
            Self::NoMatchingChain => "the selected face-lineage pair has no common boundary chain",
            Self::AmbiguousChain => {
                "the face-lineage pair names multiple disconnected chains; persistent edge lineage or a piece key is required"
            }
            Self::BranchingChain => "the selected face pair branches at a design vertex",
            Self::InvalidIncidence => "shell faces or coedges do not match exact block incidence",
            Self::TraceMismatch => "a shell coedge does not equal its derived block-edge span",
        }
    }
}

/// Selection identity available from today's model: the two adjacent design
/// faces. The pair is canonicalized by `new`; it contains no block or geometry
/// identifiers.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DesignChainSelection {
    pub incident_faces: [LineageKey; 2],
}

impl DesignChainSelection {
    pub fn new(first: LineageKey, second: LineageKey) -> Result<Self, SelectionRefusal> {
        if first == second {
            return Err(SelectionRefusal::InvalidSelection);
        }
        let incident_faces = if first < second {
            [first, second]
        } else {
            [second, first]
        };
        Ok(Self { incident_faces })
    }

    pub fn incident_faces(&self) -> &[LineageKey; 2] {
        &self.incident_faces
    }
}

/// One block edge participating in a selected design-edge segment.
/// `fixed_sides` are the two exact block-face constraints; the remaining
/// tensor axis is `parameter_axis`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BlockEdgeSpan {
    pub block: String,
    pub parameter_axis: usize,
    pub fixed_sides: [BlockSide; 2],
    /// Parameter-increasing direction agrees with this chain segment's order.
    pub increasing_follows_chain: bool,
}

/// A single shell edge segment and all exact block-edge spans that realize it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResolvedChainSegment {
    pub shell_edge: usize,
    pub from_vertex: usize,
    pub to_vertex: usize,
    pub block_spans: Vec<BlockEdgeSpan>,
}

/// A unique open chain or closed cycle selected by its two incident face
/// lineages.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResolvedDesignChain {
    pub segments: Vec<ResolvedChainSegment>,
    pub closed: bool,
}

#[derive(Debug, Clone)]
struct EdgeUse {
    face: usize,
    coedge_forward: bool,
    increasing_follows_shell: bool,
    span: BlockEdgeSpan,
}

/// Resolve a design-face pair to exact block-edge spans.
///
/// `face_lineage` must contain exactly one entry for every exterior block
/// side. The shell is checked against `enumerate_faces`, and every face and
/// coedge is checked against the corresponding stored tensor controls before
/// any selection is returned.
pub fn resolve_design_chain_spans(
    blocks: &[BracketBlock],
    shell: &BoundaryShell,
    lineage_rows: &[(BlockSide, LineageKey)],
    selection: &DesignChainSelection,
) -> Result<ResolvedDesignChain, SelectionRefusal> {
    let lineage = lineage_map(lineage_rows)?;
    if selection.incident_faces[0] == selection.incident_faces[1]
        || !lineage
            .values()
            .any(|key| key == &selection.incident_faces[0])
        || !lineage
            .values()
            .any(|key| key == &selection.incident_faces[1])
    {
        return Err(SelectionRefusal::LineageUnavailable);
    }
    let blocks_by_id = blocks
        .iter()
        .map(|block| (block.id.as_str(), block))
        .collect::<BTreeMap<_, _>>();
    if blocks_by_id.len() != blocks.len() {
        return Err(SelectionRefusal::InvalidIncidence);
    }
    let max_edge_degree = blocks
        .iter()
        .flat_map(|block| block.degrees)
        .max()
        .ok_or(SelectionRefusal::InvalidIncidence)?;
    validate_face_inventory(blocks, shell, &lineage, &blocks_by_id)?;

    let mut edge_uses = vec![Vec::<EdgeUse>::new(); shell.edges.len()];
    for (face_index, face) in shell.faces.iter().enumerate() {
        collect_face_edge_uses(
            face_index,
            face,
            shell,
            &blocks_by_id,
            max_edge_degree,
            &mut edge_uses,
        )?;
    }
    validate_edge_uses(shell, &edge_uses)?;

    let selected = selection.incident_faces.clone();
    let mut candidate_edges = BTreeSet::new();
    for (edge_index, uses) in edge_uses.iter().enumerate() {
        let [a, b] = uses.as_slice() else {
            return Err(SelectionRefusal::InvalidIncidence);
        };
        let a_key = face_lineage(&shell.faces[a.face], &lineage)?;
        let b_key = face_lineage(&shell.faces[b.face], &lineage)?;
        let pair = canonical_pair(a_key, b_key);
        if pair == selected {
            candidate_edges.insert(edge_index);
        }
    }
    if candidate_edges.is_empty() {
        return Err(SelectionRefusal::NoMatchingChain);
    }

    let (ordered, closed) = order_unique_chain(shell, &candidate_edges)?;
    let mut segments = Vec::with_capacity(ordered.len());
    for (edge_index, from, to) in ordered {
        let follows_shell = shell.edges[edge_index].vertices == [from, to];
        let mut spans = BTreeMap::<SpanKey, (BlockEdgeSpan, bool)>::new();
        for use_ in &edge_uses[edge_index] {
            let mut span = use_.span.clone();
            span.increasing_follows_chain = use_.increasing_follows_shell == follows_shell;
            let key = SpanKey::from(&span);
            match spans.get(&key) {
                Some((existing, _))
                    if existing.increasing_follows_chain != span.increasing_follows_chain =>
                {
                    return Err(SelectionRefusal::InvalidIncidence);
                }
                Some(_) => {}
                None => {
                    spans.insert(key, (span, true));
                }
            }
        }
        segments.push(ResolvedChainSegment {
            shell_edge: edge_index,
            from_vertex: from,
            to_vertex: to,
            block_spans: spans.into_values().map(|(span, _)| span).collect(),
        });
    }
    Ok(ResolvedDesignChain { segments, closed })
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct SpanKey {
    block: String,
    parameter_axis: usize,
    fixed_sides: [BlockSide; 2],
}

impl From<&BlockEdgeSpan> for SpanKey {
    fn from(span: &BlockEdgeSpan) -> Self {
        Self {
            block: span.block.clone(),
            parameter_axis: span.parameter_axis,
            fixed_sides: span.fixed_sides.clone(),
        }
    }
}

fn canonical_pair(first: &LineageKey, second: &LineageKey) -> [LineageKey; 2] {
    if first <= second {
        [first.clone(), second.clone()]
    } else {
        [second.clone(), first.clone()]
    }
}

fn lineage_map(
    rows: &[(BlockSide, LineageKey)],
) -> Result<BTreeMap<BlockSide, LineageKey>, SelectionRefusal> {
    let mut result = BTreeMap::new();
    for (side, key) in rows {
        let lateral = matches!(
            key.role,
            LineageRole::Lateral
                | LineageRole::PocketWall
                | LineageRole::ThroughWall
                | LineageRole::BoreWall
                | LineageRole::Treatment
        );
        if side.axis > 2
            || key.operation_id.trim().is_empty()
            || key.sketch_entity_id.as_deref().is_some_and(str::is_empty)
            || (lateral && key.sketch_entity_id.is_none())
            || result.insert(side.clone(), key.clone()).is_some()
        {
            return Err(SelectionRefusal::LineageUnavailable);
        }
    }
    Ok(result)
}

fn validate_face_inventory<'a>(
    blocks: &[BracketBlock],
    shell: &BoundaryShell,
    lineage: &BTreeMap<BlockSide, LineageKey>,
    blocks_by_id: &BTreeMap<&'a str, &'a BracketBlock>,
) -> Result<(), SelectionRefusal> {
    let incidence = crate::incidence::enumerate_faces(blocks)
        .map_err(|_| SelectionRefusal::InvalidIncidence)?;
    let collapsed = incidence
        .collapsed
        .iter()
        .map(|face| face.side.clone())
        .collect::<BTreeSet<_>>();
    if lineage.keys().any(|side| collapsed.contains(side)) {
        return Err(SelectionRefusal::InvalidIncidence);
    }
    let expected = incidence.exterior.into_iter().collect::<BTreeSet<_>>();
    let mut actual = BTreeSet::new();
    for face in &shell.faces {
        let side = shell_face_side(face)?;
        if collapsed.contains(&side) {
            return Err(SelectionRefusal::InvalidIncidence);
        }
        if !actual.insert(side.clone()) {
            return Err(SelectionRefusal::InvalidIncidence);
        }
        let block = blocks_by_id
            .get(face.block.as_str())
            .ok_or(SelectionRefusal::InvalidIncidence)?;
        let (degrees, controls) = extract_face(block, side.axis, side.upper);
        let stored: Vec<_> = face
            .controls
            .iter()
            .map(|point| point.map(i128::from))
            .collect();
        if degrees != face.degrees
            || !tensor_face_map_equal(degrees, &controls, face.degrees, &stored)
                .map_err(|_| SelectionRefusal::InvalidIncidence)?
        {
            return Err(SelectionRefusal::InvalidIncidence);
        }
        if !lineage.contains_key(&side) {
            return Err(SelectionRefusal::LineageUnavailable);
        }
    }
    if actual != expected || lineage.keys().cloned().collect::<BTreeSet<_>>() != expected {
        return Err(SelectionRefusal::LineageUnavailable);
    }
    Ok(())
}

fn shell_face_side(face: &ShellFace) -> Result<BlockSide, SelectionRefusal> {
    let (axis, upper) = crate::bracket_json::decode_side_name(&face.side)
        .map_err(|_| SelectionRefusal::InvalidIncidence)?;
    Ok(BlockSide {
        block: face.block.clone(),
        axis,
        upper,
    })
}

fn face_lineage<'a>(
    face: &ShellFace,
    lineage: &'a BTreeMap<BlockSide, LineageKey>,
) -> Result<&'a LineageKey, SelectionRefusal> {
    lineage
        .get(&shell_face_side(face)?)
        .ok_or(SelectionRefusal::LineageUnavailable)
}

fn extract_face(block: &BracketBlock, axis: usize, upper: bool) -> ([usize; 2], Vec<[i128; 4]>) {
    let tangent_axes = tangent_axes(axis);
    let degrees = tangent_axes.map(|a| block.degrees[a]);
    let mut points = Vec::with_capacity((degrees[0] + 1) * (degrees[1] + 1));
    for i in 0..=degrees[0] {
        for j in 0..=degrees[1] {
            let mut index = [0; 3];
            index[axis] = usize::from(upper) * block.degrees[axis];
            index[tangent_axes[0]] = i;
            index[tangent_axes[1]] = j;
            points.push(block.controls[control_index(block.degrees, index)].map(i128::from));
        }
    }
    (degrees, points)
}

fn tangent_axes(axis: usize) -> [usize; 2] {
    match axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn control_index(degrees: [usize; 3], index: [usize; 3]) -> usize {
    (index[0] * (degrees[1] + 1) + index[1]) * (degrees[2] + 1) + index[2]
}

fn tensor_face_map_equal(
    first_degree: [usize; 2],
    first: &[[i128; 4]],
    second_degree: [usize; 2],
    second: &[[i128; 4]],
) -> Result<bool, &'static str> {
    let target = first_degree
        .iter()
        .chain(&second_degree)
        .copied()
        .max()
        .ok_or("empty tensor-face degree")?;
    let first_fast = crate::exact::elevate_tensor_face(first_degree, first.to_vec(), target);
    let second_fast = crate::exact::elevate_tensor_face(second_degree, second.to_vec(), target);
    if let (Ok((_, a)), Ok((_, b))) = (first_fast, second_fast) {
        if crate::exact::homogeneous_nets_equal(&a, &b)? {
            return Ok(true);
        }
    }
    Ok(
        crate::exact::projective::canonical_face(first_degree, first, target)?
            == crate::exact::projective::canonical_face(second_degree, second, target)?,
    )
}

fn elevate_curve_for_comparison(
    controls: &[[i128; 4]],
    target_degree: usize,
) -> Result<Vec<[i128; 4]>, &'static str> {
    let degree = controls
        .len()
        .checked_sub(1)
        .ok_or("empty exact curve net")?;
    let (_, face) =
        crate::exact::elevate_tensor_face([degree, 0], controls.to_vec(), target_degree)?;
    let stride = target_degree
        .checked_add(1)
        .ok_or("exact curve comparison stride overflow")?;
    (0..=target_degree)
        .map(|index| {
            face.get(index * stride)
                .copied()
                .ok_or("invalid elevated curve net")
        })
        .collect()
}

fn bezier_curve_map_equal(first: &[[i128; 4]], second: &[[i128; 4]]) -> Result<bool, &'static str> {
    let first_degree = first.len().checked_sub(1).ok_or("empty exact curve net")?;
    let second_degree = second.len().checked_sub(1).ok_or("empty exact curve net")?;
    let target = first_degree.max(second_degree);
    let first_fast = elevate_curve_for_comparison(first, target);
    let second_fast = elevate_curve_for_comparison(second, target);
    if let (Ok(a), Ok(b)) = (first_fast, second_fast) {
        if crate::exact::homogeneous_nets_equal(&a, &b)? {
            return Ok(true);
        }
    }
    Ok(crate::exact::projective::canonical_curve(first, target)?
        == crate::exact::projective::canonical_curve(second, target)?)
}

fn edge_span_for_slot(
    face: &ShellFace,
    side_slot: usize,
    block: &BracketBlock,
) -> Result<(BlockEdgeSpan, bool, Vec<[i128; 4]>), SelectionRefusal> {
    if side_slot > 3 {
        return Err(SelectionRefusal::InvalidIncidence);
    }
    let face_side = shell_face_side(face)?;
    let tangent = tangent_axes(face_side.axis);
    let original_slot = if face.same_sense {
        side_slot
    } else {
        3 - side_slot
    };
    let (parameter_axis, fixed_axis, fixed_upper) = match original_slot {
        0 => (tangent[0], tangent[1], false),
        1 => (tangent[1], tangent[0], true),
        2 => (tangent[0], tangent[1], true),
        _ => (tangent[1], tangent[0], false),
    };
    let increasing_follows_face = (original_slot < 2) == face.same_sense;
    let mut fixed_sides = [
        face_side,
        BlockSide {
            block: block.id.clone(),
            axis: fixed_axis,
            upper: fixed_upper,
        },
    ];
    fixed_sides.sort();
    if fixed_sides[0].axis == fixed_sides[1].axis {
        return Err(SelectionRefusal::InvalidIncidence);
    }
    let degrees = block.degrees;
    let mut controls = Vec::with_capacity(degrees[parameter_axis] + 1);
    for parameter_index in 0..=degrees[parameter_axis] {
        let mut index = [0; 3];
        index[parameter_axis] = parameter_index;
        for fixed in &fixed_sides {
            index[fixed.axis] = usize::from(fixed.upper) * degrees[fixed.axis];
        }
        controls.push(block.controls[control_index(degrees, index)].map(i128::from));
    }
    Ok((
        BlockEdgeSpan {
            block: block.id.clone(),
            parameter_axis,
            fixed_sides,
            increasing_follows_chain: false,
        },
        increasing_follows_face,
        controls,
    ))
}

fn collect_face_edge_uses(
    face_index: usize,
    face: &ShellFace,
    shell: &BoundaryShell,
    blocks_by_id: &BTreeMap<&str, &BracketBlock>,
    max_edge_degree: usize,
    uses: &mut [Vec<EdgeUse>],
) -> Result<(), SelectionRefusal> {
    if face.loop_edges.len() != face.loop_sides.len() || face.loop_edges.len() < 3 {
        return Err(SelectionRefusal::InvalidIncidence);
    }
    let block = blocks_by_id
        .get(face.block.as_str())
        .ok_or(SelectionRefusal::InvalidIncidence)?;
    let mut seen_sides = BTreeSet::new();
    let mut oriented = Vec::with_capacity(face.loop_edges.len());
    for (&(edge_index, forward), &side_slot) in face.loop_edges.iter().zip(&face.loop_sides) {
        if edge_index >= shell.edges.len() || !seen_sides.insert(side_slot) {
            return Err(SelectionRefusal::InvalidIncidence);
        }
        let edge = &shell.edges[edge_index];
        if edge.vertices[0] == edge.vertices[1]
            || edge.controls.len().saturating_sub(1) > max_edge_degree
            || edge
                .vertices
                .iter()
                .any(|&vertex| vertex >= shell.vertices.len())
        {
            return Err(SelectionRefusal::InvalidIncidence);
        }
        let (span, increasing_follows_face, mut controls) =
            edge_span_for_slot(face, side_slot, block)?;
        let follows_shell = increasing_follows_face == forward;
        if !follows_shell {
            controls.reverse();
        }
        let edge_controls = edge
            .controls
            .iter()
            .map(|point| point.map(i128::from))
            .collect::<Vec<_>>();
        if !bezier_curve_map_equal(&controls, &edge_controls)
            .map_err(|_| SelectionRefusal::TraceMismatch)?
            || !edge_endpoints_match(edge, shell)
        {
            return Err(SelectionRefusal::TraceMismatch);
        }
        let endpoints = if forward {
            edge.vertices
        } else {
            [edge.vertices[1], edge.vertices[0]]
        };
        oriented.push(endpoints);
        uses[edge_index].push(EdgeUse {
            face: face_index,
            coedge_forward: forward,
            increasing_follows_shell: follows_shell,
            span,
        });
    }
    for index in 0..oriented.len() {
        if oriented[index][1] != oriented[(index + 1) % oriented.len()][0] {
            return Err(SelectionRefusal::InvalidIncidence);
        }
    }
    Ok(())
}

fn edge_endpoints_match(edge: &crate::boundary_shell::ShellEdge, shell: &BoundaryShell) -> bool {
    if edge.controls.len() < 2 {
        return false;
    }
    let controls =
        [edge.controls[0], *edge.controls.last().unwrap()].map(|point| point.map(i128::from));
    let Ok(points) = crate::exact::normalize_homogeneous_points(&controls) else {
        return false;
    };
    points[0] == shell.vertices[edge.vertices[0]] && points[1] == shell.vertices[edge.vertices[1]]
}

fn validate_edge_uses(
    shell: &BoundaryShell,
    uses: &[Vec<EdgeUse>],
) -> Result<(), SelectionRefusal> {
    for (index, edge_uses) in uses.iter().enumerate() {
        let [first, second] = edge_uses.as_slice() else {
            return Err(SelectionRefusal::InvalidIncidence);
        };
        if first.face == second.face || first.coedge_forward == second.coedge_forward {
            return Err(SelectionRefusal::InvalidIncidence);
        }
        let edge = &shell.edges[index];
        if edge.vertices[0] == edge.vertices[1] || edge.controls.len() < 2 {
            return Err(SelectionRefusal::InvalidIncidence);
        }
    }
    Ok(())
}

fn order_unique_chain(
    shell: &BoundaryShell,
    edges: &BTreeSet<usize>,
) -> Result<(Vec<(usize, usize, usize)>, bool), SelectionRefusal> {
    let mut vertex_edges = BTreeMap::<usize, Vec<usize>>::new();
    for &edge_index in edges {
        for &vertex in &shell.edges[edge_index].vertices {
            vertex_edges.entry(vertex).or_default().push(edge_index);
        }
    }
    let connected = connected_edge_count(shell, edges, &vertex_edges)?;
    if connected != edges.len() {
        return Err(SelectionRefusal::AmbiguousChain);
    }
    if vertex_edges.values().any(|incident| incident.len() > 2) {
        return Err(SelectionRefusal::BranchingChain);
    }
    let start_vertices = vertex_edges
        .iter()
        .filter_map(|(&vertex, incident)| (incident.len() == 1).then_some(vertex))
        .collect::<Vec<_>>();
    let closed = start_vertices.is_empty();
    if (!closed && start_vertices.len() != 2)
        || (closed && vertex_edges.values().any(|incident| incident.len() != 2))
    {
        return Err(SelectionRefusal::InvalidIncidence);
    }
    let (mut current_vertex, first_edge, first_to) = if closed {
        let edge_index = *edges.first().ok_or(SelectionRefusal::NoMatchingChain)?;
        let [from, to] = shell.edges[edge_index].vertices;
        (from, edge_index, to)
    } else {
        (start_vertices[0], usize::MAX, usize::MAX)
    };
    let mut ordered = Vec::with_capacity(edges.len());
    let mut used = BTreeSet::new();
    let mut previous_edge = None;
    if closed {
        ordered.push((first_edge, current_vertex, first_to));
        used.insert(first_edge);
        previous_edge = Some(first_edge);
        current_vertex = first_to;
    }
    while used.len() < edges.len() {
        let next = vertex_edges
            .get(&current_vertex)
            .ok_or(SelectionRefusal::InvalidIncidence)?
            .iter()
            .copied()
            .filter(|edge| Some(*edge) != previous_edge && !used.contains(edge))
            .collect::<Vec<_>>();
        let [edge_index] = next.as_slice() else {
            return Err(SelectionRefusal::InvalidIncidence);
        };
        let edge = &shell.edges[*edge_index];
        let next_vertex = if edge.vertices[0] == current_vertex {
            edge.vertices[1]
        } else if edge.vertices[1] == current_vertex {
            edge.vertices[0]
        } else {
            return Err(SelectionRefusal::InvalidIncidence);
        };
        ordered.push((*edge_index, current_vertex, next_vertex));
        used.insert(*edge_index);
        previous_edge = Some(*edge_index);
        current_vertex = next_vertex;
    }
    if closed {
        if current_vertex != ordered[0].1 {
            return Err(SelectionRefusal::InvalidIncidence);
        }
    } else if vertex_edges[&current_vertex].len() != 1 {
        return Err(SelectionRefusal::InvalidIncidence);
    }
    if !closed && first_edge != usize::MAX {
        return Err(SelectionRefusal::InvalidIncidence);
    }
    Ok((ordered, closed))
}

fn connected_edge_count(
    shell: &BoundaryShell,
    edges: &BTreeSet<usize>,
    vertex_edges: &BTreeMap<usize, Vec<usize>>,
) -> Result<usize, SelectionRefusal> {
    let start = *edges.first().ok_or(SelectionRefusal::NoMatchingChain)?;
    let mut seen_edges = BTreeSet::new();
    let mut pending = vec![start];
    while let Some(edge_index) = pending.pop() {
        if !seen_edges.insert(edge_index) {
            continue;
        }
        for vertex in shell.edges[edge_index].vertices {
            let incident = vertex_edges
                .get(&vertex)
                .ok_or(SelectionRefusal::InvalidIncidence)?;
            pending.extend(
                incident
                    .iter()
                    .copied()
                    .filter(|edge| !seen_edges.contains(edge)),
            );
        }
    }
    Ok(seen_edges.len())
}

#[cfg(test)]
#[path = "selection_tests.rs"]
mod tests;
