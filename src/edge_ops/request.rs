//! Preflight, native construction dispatch and atomic history transactions.
//! Classification alone never admits a CAD operation.
#[path = "native_perimeter_request.rs"]
pub(crate) mod native_perimeter;
#[path = "perforated_perimeter.rs"]
pub(crate) mod perforated_perimeter;
#[path = "rectangular_perimeter.rs"]
mod rectangular_perimeter;

use super::*;
use crate::{
    boundary_shell::{BoundaryShell, ShellFace},
    bracket::BracketBlock,
    edge_ops::local_edge_span::selection::{
        resolve_design_chain_spans, DesignChainSelection, ResolvedDesignChain, SelectionRefusal,
    },
    incidence::BlockSide,
    json::object,
    sketch_arrangement::{LineageKey, LineageRole},
};
use num_rational::BigRational as Q;
use num_traits::Zero;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RequestFailure {
    pub code: RefusalCode,
    pub details: RefusalDetails,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ClassifiedChain {
    pub adjacent_design_faces: [String; 2],
    /// Only a unique connected component of a face pair currently has a
    /// qualified piece identity. Multiple components are refused, not ranked
    /// by coordinates, block identifiers or incidental shell order.
    pub piece_index: usize,
    pub class: EdgeClass,
    pub partition_edges: Vec<usize>,
}

#[derive(Debug, Clone)]
struct FaceSource {
    name: String,
    role: String,
    key: LineageKey,
}

fn failure(code: RefusalCode, explanation: impl Into<String>) -> RequestFailure {
    RequestFailure {
        code,
        details: RefusalDetails {
            crease_chains: Vec::new(),
            measured_quantity: None,
            explanation: explanation.into(),
        },
    }
}

/// Canonical semantic name; the tuple includes no block or host index.
pub fn design_face_name(operation: &str, role: &str, entity: Option<&str>) -> String {
    Json::Array(vec![
        Json::String(operation.into()),
        Json::String(role.into()),
        entity.map(|s| Json::String(s.into())).unwrap_or(Json::Null),
    ])
    .to_string()
}

fn source(face: &Json) -> Result<FaceSource, &'static str> {
    let lineage = face.field("lineage")?;
    let operation = lineage.field("operation_id")?.text()?;
    let role = lineage.field("role")?.text()?;
    let entity = match lineage.field("sketch_entity_id") {
        Ok(Json::Null) | Err(_) => None,
        Ok(value) => Some(value.text()?),
    };
    let lateral = matches!(
        role,
        "lateral" | "pocket_wall" | "through_wall" | "bore_wall" | "treatment"
    );
    if operation.is_empty()
        || entity.is_some_and(str::is_empty)
        || (lateral && entity.is_none())
        || !matches!(
            role,
            "cap_start"
                | "cap_end"
                | "pocket_floor"
                | "lateral"
                | "pocket_wall"
                | "through_wall"
                | "bore_wall"
                | "treatment"
        )
    {
        return Err("incomplete or unknown operation/entity lineage");
    }
    let role_key = match role {
        "cap_start" => LineageRole::CapStart,
        "cap_end" => LineageRole::CapEnd,
        "lateral" => LineageRole::Lateral,
        "pocket_floor" => LineageRole::PocketFloor,
        "pocket_wall" => LineageRole::PocketWall,
        "through_wall" => LineageRole::ThroughWall,
        "bore_wall" => LineageRole::BoreWall,
        "treatment" => LineageRole::Treatment,
        _ => return Err("incomplete or unknown operation/entity lineage"),
    };
    let key = LineageKey {
        operation_id: operation.to_owned(),
        role: role_key,
        sketch_entity_id: entity.map(str::to_owned),
    };
    Ok(FaceSource {
        name: design_face_name(operation, role, entity),
        role: role.into(),
        key,
    })
}

fn sources(model: &Json) -> Result<BTreeMap<(String, String), FaceSource>, RequestFailure> {
    let rows = model
        .field("design_faces")
        .and_then(Json::items)
        .map_err(|e| failure(RefusalCode::LineageUnavailable, e))?;
    let mut result = BTreeMap::new();
    for row in rows {
        let parsed = (|| {
            let key = (
                row.field("block")?.text()?.to_owned(),
                row.field("side")?.text()?.to_owned(),
            );
            Ok::<_, &'static str>((key, source(row)?))
        })()
        .map_err(|e| failure(RefusalCode::LineageUnavailable, e))?;
        if result.insert(parsed.0, parsed.1).is_some() {
            return Err(failure(
                RefusalCode::LineageUnavailable,
                "duplicate patch lineage",
            ));
        }
    }
    Ok(result)
}

fn point(h: [i64; 4]) -> [Q; 3] {
    std::array::from_fn(|a| Q::new(h[a].into(), h[3].into()))
}

/// Coefficient identity for a straight orthogonal tensor extrusion along w.
/// This sufficient predicate is conservative under nontrivial gauge changes.
fn sweep(block: &BracketBlock) -> Option<[Q; 3]> {
    let [p, q, r] = block.degrees;
    if r == 0
        || block.controls.len() != (p + 1) * (q + 1) * (r + 1)
        || block.controls.iter().any(|h| h[3] <= 0)
    {
        return None;
    }
    let first = point(block.controls[0]);
    let last = point(block.controls[r]);
    let direction: [Q; 3] = std::array::from_fn(|a| &last[a] - &first[a]);
    if direction.iter().all(Zero::is_zero) {
        return None;
    }
    for row in block.controls.chunks(r + 1) {
        let start = point(row[0]);
        let plane = (0..3)
            .map(|a| (&start[a] - &first[a]) * &direction[a])
            .sum::<Q>();
        if !plane.is_zero() {
            return None;
        }
        for (k, h) in row.iter().enumerate() {
            if h[3] != row[0][3] {
                return None;
            }
            let actual = point(*h);
            let t = Q::new(k.into(), r.into());
            if (0..3).any(|a| actual[a] != &start[a] + &t * &direction[a]) {
                return None;
            }
        }
    }
    Some(direction)
}

fn lateral(role: &str) -> bool {
    matches!(
        role,
        "lateral" | "pocket_wall" | "through_wall" | "bore_wall"
    )
}

// A rounded stock layer can have nonlinear speed through its thickness.
// An exact normal translation of the wall's limiting row proves the right
// angle at the lip without requiring an affine parameterization of the block.
fn orthogonal_through_rim(
    cap: &crate::boundary_shell::ShellFace,
    wall: &crate::boundary_shell::ShellFace,
    edge: usize,
) -> bool {
    use crate::edge_treatment_plan::{face_row, limiting_row};
    let Some((side, &(_, forward))) = wall
        .loop_sides
        .iter()
        .zip(&wall.loop_edges)
        .find(|(_, (e, _))| *e == edge)
    else {
        return false;
    };
    let rim = face_row(wall, *side, forward, 0);
    let Ok(inner) = limiting_row(wall, *side, forward) else {
        return false;
    };
    let delta = |a, b| {
        let (a, b) = (point(a), point(b));
        std::array::from_fn(|i| &b[i] - &a[i])
    };
    let normal: [Q; 3] = delta(rim[0], inner[0]);
    if normal.iter().all(Zero::is_zero) {
        return false;
    }
    rim.iter().zip(&inner).all(|(&a, &b)| {
        i128::from(a[3]) * i128::from(inner[0][3]) == i128::from(b[3]) * i128::from(rim[0][3])
            && delta(a, b) == normal
    }) && cap
        .controls
        .iter()
        .all(|&h| crate::exact::vector::dot3_q(&normal, &delta(rim[0], h)).is_zero())
}

fn edge_class(
    shell: &BoundaryShell,
    edge: usize,
    uses: &[usize],
    lineage: &[FaceSource],
    directions: &BTreeMap<String, Option<[Q; 3]>>,
) -> EdgeClass {
    let [a, b] = uses else {
        return EdgeClass::X;
    };
    let roles = [&lineage[*a].role[..], &lineage[*b].role[..]];
    for (cap, wall, cap_role, wall_role) in
        [(*a, *b, roles[0], roles[1]), (*b, *a, roles[1], roles[0])]
    {
        if wall_role == "through_wall"
            && matches!(cap_role, "cap_start" | "cap_end")
            && orthogonal_through_rim(&shell.faces[cap], &shell.faces[wall], edge)
        {
            return EdgeClass::C;
        }
    }
    let Some(Some(da)) = directions.get(&shell.faces[*a].block) else {
        return EdgeClass::X;
    };
    let Some(Some(db)) = directions.get(&shell.faces[*b].block) else {
        return EdgeClass::X;
    };
    if !crate::exact::rational_vectors_parallel(da, db) {
        return EdgeClass::X;
    }
    let points: Vec<_> = shell.edges[edge]
        .controls
        .iter()
        .copied()
        .map(point)
        .collect();
    let differences: Vec<[Q; 3]> = points
        .iter()
        .skip(1)
        .map(|p| std::array::from_fn(|i| &p[i] - &points[0][i]))
        .collect();
    if roles.iter().all(|r| lateral(r))
        && differences
            .iter()
            .all(|v| crate::exact::rational_vectors_parallel(v, da))
    {
        return EdgeClass::V;
    }
    if !differences
        .iter()
        .all(|v| (0..3).map(|i| &v[i] * &da[i]).sum::<Q>().is_zero())
    {
        return EdgeClass::X;
    }
    for (cap, wall) in [(roles[0], roles[1]), (roles[1], roles[0])] {
        if lateral(wall) {
            if matches!(cap, "cap_start" | "cap_end") {
                return EdgeClass::C;
            }
            if cap == "pocket_floor" {
                return EdgeClass::F;
            }
        }
    }
    EdgeClass::X
}

/// Inventory only. A class does not certify an offset, a junction or an edit.
pub fn classify_model(model: &Json) -> Result<Vec<ClassifiedChain>, RequestFailure> {
    crate::complex_audit::audit_native_model(model)
        .map_err(|e| failure(RefusalCode::OperandNotNative, e))?;
    classify_audited_model(model)
}

pub(crate) fn classify_audited_model(model: &Json) -> Result<Vec<ClassifiedChain>, RequestFailure> {
    let provenance = sources(model)?;
    let report = object([
        ("status", Json::String("valid".into())),
        ("cavities", Json::Number("0".into())),
    ]);
    let shell = crate::boundary_shell::shell_from_faces_unclassified(
        model,
        &report,
        "edge_request_preflight",
    )
    .map_err(|e| failure(RefusalCode::OperandNotNative, e))?;
    let lineage = shell
        .faces
        .iter()
        .map(|face| {
            provenance
                .get(&(face.block.clone(), face.side.clone()))
                .cloned()
                .ok_or_else(|| {
                    failure(
                        RefusalCode::LineageUnavailable,
                        "boundary patch has no lineage",
                    )
                })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let blocks = crate::bracket_json::decode_blocks(model)
        .map_err(|e| failure(RefusalCode::OperandNotNative, e))?;
    let directions = blocks.iter().map(|b| (b.id.clone(), sweep(b))).collect();
    let creases = crate::edge_treatment_plan::crease_plan(&shell)
        .map_err(|e| failure(RefusalCode::UnsupportedEdgeClass, e))?;
    let mut uses = vec![Vec::new(); shell.edges.len()];
    for (f, face) in shell.faces.iter().enumerate() {
        for &(e, _) in &face.loop_edges {
            uses[e].push(f);
        }
    }
    let mut groups: BTreeMap<[String; 2], Vec<(usize, EdgeClass)>> = BTreeMap::new();
    for e in creases.segments {
        let [a, b] = uses[e].as_slice() else {
            return Err(failure(
                RefusalCode::UnsupportedEdgeClass,
                "non-manifold crease",
            ));
        };
        if lineage[*a].name == lineage[*b].name {
            continue;
        }
        let mut pair = [lineage[*a].name.clone(), lineage[*b].name.clone()];
        pair.sort();
        groups
            .entry(pair)
            .or_default()
            .push((e, edge_class(&shell, e, &uses[e], &lineage, &directions)));
    }
    groups
        .into_iter()
        .map(|(pair, edges)| chain(&shell, pair, edges))
        .collect()
}

pub(crate) fn chain(
    shell: &BoundaryShell,
    pair: [String; 2],
    edges: Vec<(usize, EdgeClass)>,
) -> Result<ClassifiedChain, RequestFailure> {
    let mut remaining: BTreeSet<_> = edges.iter().map(|(e, _)| *e).collect();
    let mut pending = vec![*remaining
        .first()
        .ok_or_else(|| failure(RefusalCode::HostIdentificationFailed, "empty chain"))?];
    while let Some(e) = pending.pop() {
        if !remaining.remove(&e) {
            continue;
        }
        pending.extend(remaining.iter().copied().filter(|&other| {
            shell.edges[other]
                .vertices
                .iter()
                .any(|v| shell.edges[e].vertices.contains(v))
        }));
    }
    if !remaining.is_empty() {
        return Err(failure(
            RefusalCode::HostIdentificationFailed,
            "face pair has multiple components; stable piece lineage is unavailable",
        ));
    }
    let class = edges[0].1;
    let class = if edges.iter().all(|(_, c)| *c == class) {
        class
    } else {
        EdgeClass::X
    };
    Ok(ClassifiedChain {
        adjacent_design_faces: pair,
        piece_index: 0,
        class,
        partition_edges: edges.into_iter().map(|(e, _)| e).collect(),
    })
}

pub fn classify_request(
    request: &EdgeTreatmentRequest,
) -> Result<Vec<ClassifiedChain>, RequestFailure> {
    select_inventory(request, || classify_model(&request.operand))
}

pub(crate) fn select_inventory(
    request: &EdgeTreatmentRequest,
    inventory: impl FnOnce() -> Result<Vec<ClassifiedChain>, RequestFailure>,
) -> Result<Vec<ClassifiedChain>, RequestFailure> {
    let sizes = match request.operation {
        EdgeOperation::Fillet { radius_mm } => [radius_mm, radius_mm],
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => [setback_first_mm, setback_second_mm],
    };
    if sizes.iter().any(|s| !s.is_positive())
        || request
            .approximation_override_mm
            .is_some_and(|s| !s.is_positive())
    {
        return Err(failure(
            RefusalCode::OffsetNotCertifiable,
            "sizes and approximation override must be positive rationals",
        ));
    }
    if matches!(request.selection.target, SelectionTarget::Vertex { .. }) {
        return Err(failure(
            RefusalCode::JunctionUnsupported {
                kind: JunctionKind::UnsupportedCornerGeometry,
            },
            "vertex junction construction is not qualified",
        ));
    }
    if request.selection.include_tangent_chain == Some(true) {
        return Err(failure(
            RefusalCode::JunctionUnsupported {
                kind: JunctionKind::UnsupportedCornerGeometry,
            },
            "cross-entity tangent-chain expansion is not qualified",
        ));
    }
    let all = inventory()?;
    let selected: Vec<_> = all
        .into_iter()
        .filter(|c| match &request.selection.target {
            SelectionTarget::Face { design_face } => c.adjacent_design_faces.contains(design_face),
            SelectionTarget::Edge {
                adjacent_design_faces,
                piece_index,
            } => {
                let mut pair = adjacent_design_faces.clone();
                pair.sort();
                pair == c.adjacent_design_faces && *piece_index == c.piece_index
            }
            SelectionTarget::OuterCapEdges {
                design_face,
                lateral_faces,
            } => {
                c.adjacent_design_faces.contains(design_face)
                    && lateral_faces
                        .iter()
                        .any(|wall| c.adjacent_design_faces.contains(wall))
            }
            SelectionTarget::Vertex { .. } => false,
        })
        .collect();
    if selected.is_empty() {
        return Err(failure(
            RefusalCode::HostIdentificationFailed,
            "no crease matches the semantic selection",
        ));
    }
    if selected.iter().any(|c| c.class == EdgeClass::X) {
        return Err(failure(
            RefusalCode::UnsupportedEdgeClass,
            "selection is not a qualified orthogonal extrusion crease",
        ));
    }
    Ok(selected)
}

fn block_side(face: &ShellFace) -> Result<BlockSide, RequestFailure> {
    let bytes = face.side.as_bytes();
    if bytes.len() != 2 {
        return Err(failure(
            RefusalCode::OperandNotNative,
            "boundary shell contains a malformed tensor side",
        ));
    }
    let axis = match bytes[0] {
        b'u' => 0,
        b'v' => 1,
        b'w' => 2,
        _ => {
            return Err(failure(
                RefusalCode::OperandNotNative,
                "boundary shell contains an unknown tensor axis",
            ));
        }
    };
    let upper = match bytes[1] {
        b'0' => false,
        b'1' => true,
        _ => {
            return Err(failure(
                RefusalCode::OperandNotNative,
                "boundary shell contains an unknown tensor side",
            ));
        }
    };
    Ok(BlockSide {
        block: face.block.clone(),
        axis,
        upper,
    })
}

fn selection_failure(reason: SelectionRefusal) -> RequestFailure {
    let code = match reason {
        SelectionRefusal::LineageUnavailable => RefusalCode::LineageUnavailable,
        SelectionRefusal::InvalidIncidence | SelectionRefusal::TraceMismatch => {
            RefusalCode::OperandNotNative
        }
        SelectionRefusal::InvalidSelection
        | SelectionRefusal::NoMatchingChain
        | SelectionRefusal::AmbiguousChain
        | SelectionRefusal::BranchingChain => RefusalCode::HostIdentificationFailed,
    };
    failure(code, reason.explanation())
}

/// Resolve classified semantic selections against exact shell coedges and
/// their block-edge spans. This is the hand-off point to local constructors;
/// it deliberately does not treat selection resolution as a solid edit.
pub(super) fn resolve_selected_spans(
    model: &Json,
    chains: &[ClassifiedChain],
) -> Result<Vec<ResolvedDesignChain>, RequestFailure> {
    let provenance = sources(model)?;
    let report = object([
        ("status", Json::String("valid".into())),
        ("cavities", Json::Number("0".into())),
    ]);
    let shell = crate::boundary_shell::shell_from_faces_unclassified(
        model,
        &report,
        "edge_treatment_selection",
    )
    .map_err(|e| failure(RefusalCode::OperandNotNative, e))?;
    let blocks = crate::bracket_json::decode_blocks(model)
        .map_err(|e| failure(RefusalCode::OperandNotNative, e))?;
    let lineage_rows = shell
        .faces
        .iter()
        .map(|face| {
            let source = provenance
                .get(&(face.block.clone(), face.side.clone()))
                .ok_or_else(|| {
                    failure(
                        RefusalCode::LineageUnavailable,
                        "selected boundary patch has no semantic lineage",
                    )
                })?;
            Ok((block_side(face)?, source.key.clone()))
        })
        .collect::<Result<Vec<_>, RequestFailure>>()?;
    let key_by_name: BTreeMap<_, _> = provenance
        .values()
        .map(|source| (source.name.clone(), source.key.clone()))
        .collect();
    chains
        .iter()
        .map(|chain| {
            if chain.piece_index != 0 {
                return Err(failure(
                    RefusalCode::HostIdentificationFailed,
                    "selected piece index has no explicit design-edge lineage",
                ));
            }
            let first = key_by_name
                .get(&chain.adjacent_design_faces[0])
                .cloned()
                .ok_or_else(|| {
                    failure(
                        RefusalCode::LineageUnavailable,
                        "selected first design face has no lineage key",
                    )
                })?;
            let second = key_by_name
                .get(&chain.adjacent_design_faces[1])
                .cloned()
                .ok_or_else(|| {
                    failure(
                        RefusalCode::LineageUnavailable,
                        "selected second design face has no lineage key",
                    )
                })?;
            let selection = DesignChainSelection::new(first, second).map_err(selection_failure)?;
            resolve_design_chain_spans(&blocks, &shell, &lineage_rows, &selection)
                .map_err(selection_failure)
        })
        .collect()
}

/// Build the geometric candidate without attaching history. The same function
/// is used by the public transaction and by deterministic history replay.
pub(crate) fn construct_treat_edges_geometry(
    request: &EdgeTreatmentRequest,
) -> Result<(Json, ConstructionReport), RequestFailure> {
    if request.regularity == RegularityMode::Analysis {
        return Err(failure(
            RefusalCode::AnalysisModeUnavailable,
            "analysis qualification for collapsed edge-treatment geometry is deferred",
        ));
    }
    let chains = classify_request(request)?;
    let resolved = resolve_selected_spans(&request.operand, &chains)?;
    if let SelectionTarget::Face { design_face } = &request.selection.target {
        if chains.len() == 4 && chains.iter().all(|chain| chain.class == EdgeClass::C) {
            return rectangular_perimeter::construct(request, design_face, &chains);
        }
    }
    if chains.len() != 1 || resolved.len() != 1 {
        let mut error = failure(
            RefusalCode::JunctionUnsupported {
                kind: JunctionKind::UnsupportedCreaseCount,
            },
            "the current constructor accepts one selected design-edge chain per operation",
        );
        error.details.crease_chains = chains
            .iter()
            .map(|chain| format!("{:?}", chain.adjacent_design_faces))
            .collect();
        return Err(error);
    }
    let chain = &chains[0];
    if !matches!(chain.class, EdgeClass::C | EdgeClass::V) {
        return Err(failure(
            RefusalCode::UnsupportedEdgeClass,
            "the native affine tile currently supports one straight cap edge (C) or extrusion edge (V)",
        ));
    }
    let resolved_chain = &resolved[0];
    if resolved_chain.closed && chain.class == EdgeClass::C {
        let blocks = crate::bracket_json::decode_blocks(&request.operand)
            .map_err(|error| failure(RefusalCode::OperandNotNative, error))?;
        let result = super::curved_cap::apply_closed_cap(request, &blocks, chain, resolved_chain);
        return annotate_construction(result, request, chain);
    }
    if resolved_chain.closed || resolved_chain.segments.is_empty() {
        return Err(failure(
            RefusalCode::UnsupportedEdgeClass,
            "the native cap-edge tile currently requires an open design-edge chain",
        ));
    }
    let spans = resolved_chain
        .segments
        .iter()
        .flat_map(|segment| segment.block_spans.iter().cloned())
        .collect::<Vec<_>>();
    if spans.is_empty() {
        return Err(failure(
            RefusalCode::UnsupportedEdgeClass,
            "the selected design-edge chain has no resolvable block spans",
        ));
    }
    let blocks = crate::bracket_json::decode_blocks(&request.operand)
        .map_err(|error| failure(RefusalCode::OperandNotNative, error))?;
    let result = crate::edge_ops::local_edge_span::apply::apply_affine_cap_edge_spans(
        &request.operand,
        &blocks,
        &spans,
        &chain.adjacent_design_faces,
        chain.piece_index,
        &request.operation,
        request.regularity,
        chain.class,
    );
    annotate_construction(result, request, chain)
}

fn annotate_construction(
    mut result: Result<(Json, ConstructionReport), RequestFailure>,
    request: &EdgeTreatmentRequest,
    chain: &ClassifiedChain,
) -> Result<(Json, ConstructionReport), RequestFailure> {
    if let Err(error) = &mut result {
        if error.details.crease_chains.is_empty() {
            error.details.crease_chains.push(format!(
                "{}|{}|piece:{}",
                chain.adjacent_design_faces[0], chain.adjacent_design_faces[1], chain.piece_index
            ));
        }
        if error.code == RefusalCode::SizeExceedsLocalLimit {
            let requested = match request.operation {
                EdgeOperation::Fillet { radius_mm } => radius_mm,
                EdgeOperation::Chamfer {
                    setback_first_mm, ..
                } => setback_first_mm,
            };
            error.details.measured_quantity = Some(MeasuredQuantity {
                name: "requested setback".into(),
                value: requested,
                units: "mm".into(),
                limit: None,
            });
        }
    }
    result
}

/// Apply one request atomically and persist it as a replayable native edit.
pub fn treat_edges(request: EdgeTreatmentRequest) -> EdgeTreatmentOutcome {
    if crate::embedded_edge_edit::is_operand(&request.operand) {
        return crate::embedded_edge_edit::treat_request(request);
    }
    let previous_model = request.operand.clone();
    let fail = |error: RequestFailure| EdgeTreatmentOutcome::Refused {
        code: error.code,
        details: error.details,
        previous_model: previous_model.clone(),
    };
    if request.regularity == RegularityMode::Analysis {
        return fail(failure(
            RefusalCode::AnalysisModeUnavailable,
            "analysis qualification for collapsed edge-treatment geometry is deferred",
        ));
    }
    let after_cut = matches!(
        &request.selection.target,
        SelectionTarget::OuterCapEdges { .. }
    );
    if after_cut && request.operand.field("solidcraft_operand").is_err() {
        return match native_perimeter::construct(&request) {
            Ok((body, report)) => EdgeTreatmentOutcome::Accepted {
                model: crate::embedded_edge_edit::record_parent_lip(&request, &body),
                report,
            },
            Err(reason) => fail(reason),
        };
    }
    if !after_cut {
        if let Err(error) = classify_request(&request) {
            return fail(error);
        }
    }
    let geometry = match crate::edge_treatment_complex::audited_operand_geometry(&request.operand) {
        Ok(model) => model,
        Err(error) => {
            return fail(failure(RefusalCode::OperandNotNative, error));
        }
    };
    let mut geometric_request = request.clone();
    geometric_request.operand = geometry.clone();
    if let Some(result) = request
        .operand
        .field("solidcraft_operand")
        .ok()
        .and_then(|_| {
            super::curved_parent_edit::try_construct(&geometric_request)
                .or_else(|| super::exterior_parent_edit::try_initial(&geometric_request))
        })
    {
        return match result {
            Ok((body, report)) => {
                let model = crate::embedded_edge_edit::record_parent_lip(&request, &body);
                EdgeTreatmentOutcome::Accepted { model, report }
            }
            Err(reason) => fail(reason),
        };
    }
    let (root, mut operations) =
        match crate::edge_treatment_complex::operand_history(&request.operand) {
            Ok(Some((root, operations))) => (root, operations),
            Ok(None) => (geometry, Vec::new()),
            Err(error) => return fail(failure(RefusalCode::OperandNotNative, error)),
        };
    let result = if after_cut {
        perforated_perimeter::from_history(&geometric_request, &root, &operations)
    } else {
        construct_treat_edges_geometry(&geometric_request)
    };
    let (candidate, report) = match result {
        Ok(candidate) => candidate,
        Err(error) => return fail(error),
    };
    operations.push(crate::edge_ops::history::encode_treat_edges_v1(&request));
    let payload = match crate::edge_treatment_complex::with_operand_history(
        candidate.clone(),
        root,
        operations,
    ) {
        Ok(model) => model,
        Err(error) => return fail(failure(RefusalCode::ArithmeticOverflow, error)),
    };
    match crate::edge_treatment_complex::audited_operand_geometry(&payload) {
        Ok(replayed) if replayed == candidate => EdgeTreatmentOutcome::Accepted {
            model: payload,
            report,
        },
        Ok(_) => fail(failure(
            RefusalCode::CertificateNegative,
            "replaying the new treatment did not reproduce the candidate geometry exactly",
        )),
        Err(error) => fail(failure(RefusalCode::CertificateNegative, error)),
    }
}

/// Stable public mapping; the precise layer reason is retained in details.
pub fn offset_failure(reason: super::offset::OffsetRefusal) -> RequestFailure {
    use super::offset::OffsetRefusal as O;
    let code = match reason {
        O::StoredCoefficientOverflow => RefusalCode::ArithmeticOverflow,
        O::ArithmeticFailure => RefusalCode::CertificateIndeterminate,
        _ => RefusalCode::OffsetNotCertifiable,
    };
    failure(code, format!("planar offset: {reason:?}"))
}

/// Map approximation-layer failures without accepting an unresolved bound.
pub fn approximation_failure(reason: super::offset_approx::ApproximationRefusal) -> RequestFailure {
    use super::offset_approx::ApproximationRefusal as A;
    let code = match reason {
        A::CoefficientOverflow => RefusalCode::ArithmeticOverflow,
        A::UnresolvedSpeedBound | A::ArithmeticFailure => RefusalCode::CertificateIndeterminate,
        _ => RefusalCode::OffsetNotCertifiable,
    };
    failure(code, format!("planar offset approximation: {reason:?}"))
}

/// Retain source-span context while mapping NURBS-layer refusals to the API.
pub fn nurbs_offset_failure(reason: super::offset_nurbs::NurbsOffsetRefusal) -> RequestFailure {
    use super::offset_nurbs::NurbsOffsetRefusal as N;
    use crate::exact::nurbs::NurbsExtractionError as E;
    let code = match reason {
        N::EmptySourceIdentity => RefusalCode::LineageUnavailable,
        N::Extraction(E::CoefficientOverflow) => RefusalCode::ArithmeticOverflow,
        N::ExactOffset { reason, .. } => offset_failure(reason).code,
        N::Approximation { reason, .. } => approximation_failure(reason).code,
        N::JunctionUnsupported { .. } => RefusalCode::JunctionUnsupported {
            kind: JunctionKind::UnsupportedCornerGeometry,
        },
        _ => RefusalCode::OffsetNotCertifiable,
    };
    failure(code, format!("NURBS offset: {reason:?}"))
}
