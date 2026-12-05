//! Public transactions on prepared native parents, with exact source replay.

mod clearance;
mod floor_termination;
mod history;
mod host_projection;
mod profile_cut;
mod semantics;
mod trace_transfer;
mod volume;

use crate::{
    edge_ops::*,
    json::Json,
    nurbs_body::NurbsBody,
    nurbs_fold_edit::{edit_canonical_fold, EditedFold, FoldEditError},
};
use std::collections::{BTreeMap, BTreeSet};

pub use crate::edge_ops::request::RequestFailure;
pub use history::{
    audit_operand, export_operand_step, prepare_operand, AuthenticatedEdgeResult,
    AuthenticatedEdgeSession, SCHEMA,
};
pub(crate) use history::{record_parent_lip, ParentEdgeReference};
pub use host_projection::HostProjection;
pub use profile_cut::{cut_through_cap, CapThroughCut};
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

fn knot_closure_size<'a>(
    before: &NurbsBody,
    after: &NurbsBody,
    ids: impl Iterator<Item = &'a String>,
) -> usize {
    let mut inserted = 0;
    for id in ids {
        let (Ok(old), Ok(new)) = (before.parent(id), after.parent(id)) else {
            continue;
        };
        for axis in 0..3 {
            let mut used = vec![false; old.knots[axis].len()];
            for knot in &new.knots[axis] {
                if let Some(index) = old.knots[axis]
                    .iter()
                    .enumerate()
                    .find(|(i, value)| !used[*i] && **value == *knot)
                    .map(|(i, _)| i)
                {
                    used[index] = true;
                } else {
                    inserted += 1;
                }
            }
        }
    }
    inserted
}

fn clearance_parent_exclusions(
    fold_parent_ids: &[String],
    transaction_parent_ids: &BTreeSet<String>,
) -> Vec<BTreeSet<String>> {
    let fold_ids = fold_parent_ids.iter().cloned().collect::<BTreeSet<_>>();
    if transaction_parent_ids.len() > fold_ids.len() {
        vec![transaction_parent_ids.clone(); fold_parent_ids.len()]
    } else {
        fold_parent_ids
            .iter()
            .map(|parent_id| BTreeSet::from([parent_id.clone()]))
            .collect()
    }
}

#[derive(Clone)]
pub(super) struct State {
    baseline: NurbsBody,
    current: NurbsBody,
    latest: BTreeMap<EdgeKey, Vec<EditedFold>>,
    latest_parent_ids: BTreeMap<EdgeKey, BTreeSet<String>>,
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

fn certify_edited_interfaces(candidate: &NurbsBody, affected: &BTreeSet<String>) -> Result<()> {
    use crate::nurbs_interface::InterfaceError;
    for link in &candidate.interfaces {
        if !affected.contains(&link.first.parent_id) && !affected.contains(&link.second.parent_id) {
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
    let previous_body = state.current.clone();
    let mut candidate = state.current.clone();
    if let Some(previous_ids) = state.latest_parent_ids.get(&selected) {
        for id in previous_ids {
            let original = state
                .baseline
                .parent(id)
                .map_err(|e| error(RefusalCode::OperandNotNative, e))?
                .clone();
            let index = candidate
                .parents
                .iter()
                .position(|parent| parent.id == *id)
                .ok_or_else(|| {
                    error(RefusalCode::OperandNotNative, "replaced parent disappeared")
                })?;
            candidate.parents[index] = original;
        }
    }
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
    let fold_parent_ids = edits
        .iter()
        .map(|edit| edit.parent.id.clone())
        .collect::<BTreeSet<_>>();
    let mut affected = fold_parent_ids.clone();
    let singular_sets = if floor_termination::has_floor_lineage(&state.baseline, &edge) {
        affected.extend(floor_termination::couple_floor_traces(
            &state.baseline,
            &mut candidate,
            &edge,
            &edits,
        )?);
        floor_termination::certify_coupled_parents(&candidate, &affected)?
    } else {
        BTreeMap::new()
    };
    if state
        .latest_parent_ids
        .iter()
        .any(|(key, ids)| key != &selected && ids.iter().any(|id| affected.contains(id)))
    {
        return Err(error(
            RefusalCode::InteractionWithFeature,
            "treatment neighborhoods overlap; coupled replacement is not qualified",
        ));
    }
    certify_edited_interfaces(&candidate, &affected)?;
    candidate
        .validate_structure()
        .map_err(|e| error(RefusalCode::CertificateIndeterminate, e))?;
    candidate
        .validate_interface_orientation()
        .map_err(|e| error(RefusalCode::CertificateIndeterminate, e))?;
    let mut latest = state.latest.clone();
    latest.insert(selected.clone(), edits.clone());
    let mut latest_parent_ids = state.latest_parent_ids.clone();
    latest_parent_ids.insert(selected.clone(), affected.clone());
    for (key, transaction_edits) in &latest {
        let fold_parent_ids = transaction_edits
            .iter()
            .map(|edit| edit.parent.id.clone())
            .collect::<Vec<_>>();
        let recorded_parent_ids = latest_parent_ids.get(key).cloned().unwrap_or_default();
        let exclusions = clearance_parent_exclusions(&fold_parent_ids, &recorded_parent_ids);
        for (edit, excluded) in transaction_edits.iter().zip(&exclusions) {
            clearance::check_excluding(&candidate, edit, excluded)?;
        }
    }
    let closure_size = knot_closure_size(
        &previous_body,
        &candidate,
        affected.difference(&fold_parent_ids),
    );
    let coupled_floor = affected.len() > edits.len();
    let report = report(
        &selected,
        &edits,
        &affected,
        &singular_sets,
        closure_size,
        coupled_floor,
        change,
        bound,
    );
    state.current = candidate;
    state.latest = latest;
    state.latest_parent_ids = latest_parent_ids;
    Ok(report)
}

fn report(
    selected: &EdgeKey,
    edits: &[EditedFold],
    affected: &BTreeSet<String>,
    singular_sets: &BTreeMap<String, Vec<SingularSetRecord>>,
    closure_size: usize,
    coupled_floor: bool,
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
    let material_method = if coupled_floor {
        "fold profile volume oracle; exact lower cap contour, local 3-ball links, unchanged non-cap lower boundary, and positive interior orientation"
    } else {
        "simple separated contact region, strict span Jacobian certificate, and positive extrusion; valid-source precondition"
    };
    let mut certificates=vec![
        certificate("native_parent_identity","persistent parent IDs/count retained; the selected fold and its interface-coupled support/floor parents are edited atomically"),
        certificate("exact_interfaces","exact interface comparison on every face incident to an affected parent, with unchanged disjoint parents"),
            certificate("local_material_change",material_method),
        certificate(
            "added_material_clearance",
            if coupled_floor {
                "added-material prism separated from all non-coupled parent hulls; coupled support/floor parents are excluded only after lower-material coverage is certified"
            } else {
                "every current added-material triangle prism separated from all other parent control hulls"
            },
        ),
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
    for (parent, strata) in singular_sets {
        certificates.push(CertificateRecord {
            name: "positive_interior_orientation".into(),
            domain: parent.clone(),
            method:
                "exact homogeneous Bernstein sign; boundary singular strata are listed separately"
                    .into(),
            status: CertificateStatus::Valid,
            bound: None,
        });
        certificates.push(CertificateRecord {
            name: "boundary_singular_locus".into(),
            domain: parent.clone(),
            method: strata
                .iter()
                .map(|record| record.parameter_equation.clone())
                .collect::<Vec<_>>()
                .join(", "),
            status: CertificateStatus::Valid,
            bound: None,
        });
    }
    if coupled_floor {
        certificates.push(certificate(
            "lower_material_coverage",
            "whole-body horizontal cap boundary is the same single simple oriented polygon; the selected lower parent subset is a connected oriented 3-ball with exact interfaces, edge/vertex links, and Euler characteristic 1",
        ));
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
            singular_sets: singular_sets.values().flatten().cloned().collect(),
            certificates,
            affected_blocks: affected.iter().cloned().collect(),
            knot_closure_size: closure_size,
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

#[cfg(test)]
mod clearance_exclusion_tests {
    use super::clearance_parent_exclusions;
    use std::collections::BTreeSet;

    #[test]
    fn excludes_only_current_fold_without_coupled_parents() {
        let folds = vec!["fold-a".to_owned(), "fold-b".to_owned()];
        let recorded = folds.iter().cloned().collect::<BTreeSet<_>>();
        assert_eq!(
            clearance_parent_exclusions(&folds, &recorded),
            vec![
                BTreeSet::from(["fold-a".to_owned()]),
                BTreeSet::from(["fold-b".to_owned()])
            ]
        );
    }

    #[test]
    fn excludes_the_full_neighborhood_after_coupled_coverage() {
        let folds = vec!["fold-a".to_owned(), "fold-b".to_owned()];
        let recorded = BTreeSet::from([
            "fold-a".to_owned(),
            "fold-b".to_owned(),
            "support".to_owned(),
            "floor".to_owned(),
        ]);
        assert_eq!(
            clearance_parent_exclusions(&folds, &recorded),
            vec![recorded.clone(), recorded]
        );
    }
}
