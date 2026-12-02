//! Public transactions on prepared native parents, with exact source replay.

mod clearance;
mod history;
mod host_projection;
mod semantics;
mod volume;

use crate::{
    edge_ops::*,
    json::Json,
    nurbs_body::NurbsBody,
    nurbs_fold_edit::{edit_canonical_fold, EditedFold, FoldEditError},
};
use std::collections::{BTreeMap, BTreeSet};

pub use crate::edge_ops::request::RequestFailure;
pub use history::{audit_operand, export_operand_step, prepare_operand, SCHEMA};
pub use host_projection::HostProjection;
type Result<T> = std::result::Result<T, RequestFailure>;
type EdgeKey = ([String; 2], usize);

pub fn is_operand(model: &Json) -> bool {
    model.field("schema").and_then(Json::text) == Ok(SCHEMA)
}

fn error(code: RefusalCode, message: impl Into<String>) -> RequestFailure {
    RequestFailure {
        code,
        details: RefusalDetails {
            crease_chains: Vec::new(),
            measured_quantity: None,
            explanation: message.into(),
        },
    }
}

fn key(pair: &[String; 2], piece: usize) -> EdgeKey {
    let mut pair = pair.clone();
    pair.sort();
    (pair, piece)
}

pub(super) struct State {
    baseline: NurbsBody,
    current: NurbsBody,
    latest: BTreeMap<EdgeKey, Vec<EditedFold>>,
}

fn core_error(failure: FoldEditError) -> RequestFailure {
    use crate::{
        local_edge_span_profile::ProfileRefusal as P, nurbs_volume::NurbsVolumeError as N,
    };
    let code = match &failure {
        FoldEditError::Parent(N::CoefficientOverflow)
        | FoldEditError::CoefficientOverflow
        | FoldEditError::Profile(P::ArithmeticOverflow | P::HomogeneousControlOverflow) => {
            RefusalCode::ArithmeticOverflow
        }
        FoldEditError::Parent(N::BudgetExceeded) => RefusalCode::ClosureBudgetExceeded,
        FoldEditError::ContactOutsideFold
        | FoldEditError::TailNotMonotone
        | FoldEditError::Profile(P::NonPositiveLength | P::ContactOutsideSegment) => {
            RefusalCode::SizeExceedsLocalLimit
        }
        FoldEditError::TreatmentTouchesUnchangedBoundary => RefusalCode::InteractionWithFeature,
        FoldEditError::UnprovedSpan { certificate, .. } => {
            if certificate.status == crate::spatial_certificate::CertificateStatus::Invalid {
                RefusalCode::CertificateNegative
            } else {
                RefusalCode::CertificateIndeterminate
            }
        }
        FoldEditError::IrrationalMetricFrame | FoldEditError::Profile(_) => {
            RefusalCode::OffsetNotCertifiable
        }
        _ => RefusalCode::UnsupportedEdgeClass,
    };
    error(
        code,
        format!("native folded-parent edit refused: {failure:?}"),
    )
}

fn selected(request: &EdgeTreatmentRequest) -> Result<EdgeKey> {
    if request.regularity != RegularityMode::Geometric {
        return Err(error(
            RefusalCode::AnalysisModeUnavailable,
            "native-parent analysis qualification is deferred",
        ));
    }
    if request.selection.include_tangent_chain == Some(true) {
        return Err(error(
            RefusalCode::UnsupportedEdgeClass,
            "expansion beyond the prepared design-edge chain is not qualified",
        ));
    }
    if request
        .approximation_override_mm
        .is_some_and(|r| !r.is_positive())
    {
        return Err(error(
            RefusalCode::OffsetNotCertifiable,
            "invalid approximation override",
        ));
    }
    let positive = match request.operation {
        EdgeOperation::Fillet { radius_mm } => radius_mm.is_positive(),
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } => a.is_positive() && b.is_positive(),
    };
    if !positive {
        return Err(error(
            RefusalCode::SizeExceedsLocalLimit,
            "treatment lengths must be strictly positive",
        ));
    }
    match &request.selection.target {
        SelectionTarget::Edge {
            adjacent_design_faces,
            piece_index,
        } => Ok(key(adjacent_design_faces, *piece_index)),
        _ => Err(error(
            RefusalCode::JunctionUnsupported {
                kind: JunctionKind::UnsupportedCreaseCount,
            },
            "select one prepared extrusion-edge chain",
        )),
    }
}

fn certify_edited_interfaces(candidate: &NurbsBody, edits: &[EditedFold]) -> Result<()> {
    use crate::nurbs_interface::InterfaceError;
    let affected = edits
        .iter()
        .map(|e| e.parent.id.as_str())
        .collect::<BTreeSet<_>>();
    for link in &candidate.interfaces {
        if !affected.contains(link.first.parent_id.as_str())
            && !affected.contains(link.second.parent_id.as_str())
        {
            continue;
        }
        let parent = |id: &str| {
            candidate
                .parent(id)
                .map_err(|e| error(RefusalCode::OperandNotNative, e))
        };
        if let Err(failure) = link.compare(
            parent(&link.first.parent_id)?,
            parent(&link.second.parent_id)?,
        ) {
            let code = match failure {
                InterfaceError::TraceMismatch { .. } => RefusalCode::InteractionWithFeature,
                InterfaceError::ArithmeticOverflow => RefusalCode::ArithmeticOverflow,
                InterfaceError::BudgetExceeded { .. } => RefusalCode::ClosureBudgetExceeded,
                _ => RefusalCode::CertificateIndeterminate,
            };
            return Err(error(code, format!(
                "treatment cannot preserve interface {} / {}: {failure:?}; a coupled termination or interface construction is required",
                link.first.parent_id, link.second.parent_id
            )));
        }
    }
    Ok(())
}

fn construct(
    state: &mut State,
    request: &EdgeTreatmentRequest,
    operation_index: usize,
) -> Result<ConstructionReport> {
    let selected = selected(request)?;
    let edge = state
        .baseline
        .embedded_edges
        .iter()
        .find(|e| key(&e.adjacent_design_faces, e.piece_index) == selected)
        .ok_or_else(|| {
            error(
                RefusalCode::LineageUnavailable,
                "unknown prepared design-edge identity",
            )
        })?
        .clone();
    let mut edits = Vec::new();
    for fold in &edge.segments {
        let parent = state
            .baseline
            .parent(&fold.parent_id)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let operation = semantics::oriented_operation(&state.baseline, &edge, fold, request)?;
        edits.push(edit_canonical_fold(parent, operation).map_err(core_error)?);
    }
    let previous = state.latest.get(&selected);
    let (change, bound) = volume::delta(&edits, previous)?;
    let mut candidate = state.current.clone();
    for edit in &edits {
        let index = candidate
            .parents
            .iter()
            .position(|p| p.id == edit.parent.id)
            .ok_or_else(|| error(RefusalCode::OperandNotNative, "prepared parent disappeared"))?;
        candidate.parents[index] = edit.parent.clone();
    }
    semantics::replace_regions(
        &mut candidate,
        &state.baseline,
        &edge,
        &edits,
        operation_index,
    )?;
    certify_edited_interfaces(&candidate, &edits)?;
    candidate
        .validate_structure()
        .map_err(|e| error(RefusalCode::CertificateIndeterminate, e))?;
    let mut latest = state.latest.clone();
    latest.insert(selected.clone(), edits.clone());
    for edit in latest.values().flatten() {
        clearance::check(&candidate, edit)?;
    }
    let report = report(&selected, &edits, change, bound);
    state.current = candidate;
    state.latest = latest;
    Ok(report)
}

fn report(
    selected: &EdgeKey,
    edits: &[EditedFold],
    change: RationalMeasure,
    bound: RationalMeasure,
) -> ConstructionReport {
    let certificate = |name: &str, method: &str| CertificateRecord {
        name: name.into(),
        domain: format!("{:?}; piece {}", selected.0, selected.1),
        method: method.into(),
        status: CertificateStatus::Valid,
        bound: None,
    };
    let mut certificates=vec![
        certificate("native_parent_identity","persistent parent ID/count retained; only selected folded parents edited"),
        certificate("exact_interfaces","common temporary refinement and rational coefficient identities; neighbors unchanged"),
        certificate("local_material_change","simple separated contact triangle, strict closed-span Jacobians, positive extrusion; valid-source precondition"),
        certificate("added_material_clearance","every current added-material triangle prism separated from all other parent control hulls"),
    ];
    for edit in edits {
        for (domain, proof) in &edit.certificate.spans {
            certificates.push(CertificateRecord {
                name: "strict_span_jacobian".into(),
                domain: format!("{}: {:?}", edit.parent.id, domain),
                method: format!(
                    "outward-rounded Bernstein bounds on the complete closed extracted span; {} leaves, depth {}; empty singular set; analysis qualification deferred",
                    proof.leaves_used, proof.max_depth_reached
                ),
                status: CertificateStatus::Valid,
                bound: None,
            });
        }
    }
    certificates.push(CertificateRecord{name:"signed_volume_change".into(),domain:"selected chain".into(),
        method:"exact triangular section, rational pi enclosure or exact rational Green-integral enclosure; outward report rounding".into(),
        status:CertificateStatus::Valid,bound:Some(bound)});
    ConstructionReport {
        chains: vec![ChainConstructionReport {
            chain_id: format!("{}|{}|piece:{}", selected.0[0], selected.0[1], selected.1),
            class: EdgeClass::V,
            curve_type: CurveType::Line,
            accuracy: ConstructionAccuracy::Exact,
            approximation_bound_mm: None,
            approximation_method: None,
            regularity: RegularityMode::Geometric,
            singular_sets: Vec::new(),
            certificates,
            affected_blocks: edits.iter().map(|e| e.parent.id.clone()).collect(),
            knot_closure_size: 0,
            signed_volume_change_mm3: change,
            signed_volume_error_bound_mm3: Some(bound),
        }],
    }
}

/// Dispatch target for the existing public edge request. Refusals always
/// return the byte-identical input envelope, never a partial native candidate.
pub fn treat_request(request: EdgeTreatmentRequest) -> EdgeTreatmentOutcome {
    let previous_model = request.operand.clone();
    match history::transaction(&request) {
        Ok((model, report)) => EdgeTreatmentOutcome::Accepted { model, report },
        Err(failure) => EdgeTreatmentOutcome::Refused {
            code: failure.code,
            details: failure.details,
            previous_model,
        },
    }
}
