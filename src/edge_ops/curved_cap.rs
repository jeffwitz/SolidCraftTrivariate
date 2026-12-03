//! Public-operation assembly and evidence for closed rational cap-edge bands.

use super::{
    curved_band::CurvedBandRefusal,
    curved_collar_assembly::{assemble_closed_collar, CollarAssembly, CollarAssemblyRefusal},
    curved_volume::{measure, removed_volume_interval, report_interval},
    local_edge_span::{
        apply::{
            closure_failure, existing_treatment_ids, next_operation_id, parse_side, refusal,
            rewrite_face_row, treatment_face_row, validate_geometric_certificates,
        },
        selection::ResolvedDesignChain,
    },
    request::{ClassifiedChain, RequestFailure},
    *,
};
use crate::{
    bracket::BracketBlock,
    bracket_json,
    complex_audit::audit_complex,
    incidence::{enumerate_faces, BlockSide},
    json::{object, Json},
};
use num_rational::BigRational as Q;
use num_traits::Zero;
use std::collections::{BTreeMap, BTreeSet};

pub(super) fn source_rows(operand: &Json) -> Result<BTreeMap<BlockSide, Json>, RequestFailure> {
    let rows = operand
        .field("design_faces")
        .and_then(Json::items)
        .map_err(|e| refusal(RefusalCode::LineageUnavailable, e))?;
    let mut result = BTreeMap::new();
    for row in rows {
        let parsed = (|| {
            let id = row.field("block")?.text()?;
            let name = row.field("side")?.text()?;
            parse_side(id, name).ok_or("invalid source boundary side")
        })()
        .map_err(|e| refusal(RefusalCode::LineageUnavailable, e))?;
        if result.insert(parsed, row.clone()).is_some() {
            return Err(refusal(
                RefusalCode::LineageUnavailable,
                "duplicate source boundary owner",
            ));
        }
    }
    Ok(result)
}

pub(super) fn operation_parameters(
    request: &EdgeTreatmentRequest,
) -> Result<(Q, bool, Q), RequestFailure> {
    let (size, fillet) = match request.operation {
        EdgeOperation::Fillet { radius_mm } => (radius_mm, true),
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } if Q::new(a.numerator.into(), a.denominator.into())
            == Q::new(b.numerator.into(), b.denominator.into()) =>
        {
            (a, false)
        }
        _ => {
            return Err(refusal(
                RefusalCode::UnsupportedEdgeClass,
                "closed normal bands currently require symmetric chamfer setbacks",
            ))
        }
    };
    let size = Q::new(size.numerator.into(), size.denominator.into());
    let tolerance = request
        .approximation_override_mm
        .unwrap_or(RationalMeasure {
            numerator: crate::tolerance::APPROX.numerator,
            denominator: crate::tolerance::APPROX.denominator,
        });
    let tolerance = Q::new(tolerance.numerator.into(), tolerance.denominator.into());
    Ok((size, fillet, tolerance))
}

pub(super) fn operation_id(
    operand: &Json,
    rows: &BTreeMap<BlockSide, Json>,
) -> Result<String, RequestFailure> {
    let mut used: BTreeSet<_> = existing_treatment_ids(operand).into_iter().collect();
    for row in rows.values() {
        if let Ok(id) = row
            .field("lineage")
            .and_then(|v| v.field("operation_id"))
            .and_then(Json::text)
        {
            used.insert(id.to_owned());
        }
    }
    next_operation_id(&used)
}

fn boundary_owners(
    candidate: &CollarAssembly,
    rows: &BTreeMap<BlockSide, Json>,
    exterior: &BTreeSet<BlockSide>,
    operation: &str,
    chain_id: &str,
) -> Result<BTreeMap<BlockSide, Json>, RequestFailure> {
    let mut owners = BTreeMap::new();
    for (side, original) in &candidate.source_faces {
        if !exterior.contains(side) {
            continue;
        }
        let row = rows.get(original).ok_or_else(|| {
            refusal(
                RefusalCode::LineageUnavailable,
                "curved exterior has no original owner",
            )
        })?;
        let replacement = rewrite_face_row(row, side)?;
        if owners.insert(side.clone(), replacement).is_some() {
            return Err(refusal(
                RefusalCode::LineageUnavailable,
                "curved exterior has duplicate source owners",
            ));
        }
    }
    for side in &candidate.treatment_faces {
        if !exterior.contains(side)
            || owners
                .insert(side.clone(), treatment_face_row(side, operation, chain_id)?)
                .is_some()
        {
            return Err(refusal(
                RefusalCode::LineageUnavailable,
                "curved treatment face is not a unique exterior side",
            ));
        }
    }
    if owners.keys().cloned().collect::<BTreeSet<_>>() != *exterior {
        return Err(refusal(
            RefusalCode::LineageUnavailable,
            "curved candidate has an unowned exterior side",
        ));
    }
    Ok(owners)
}

fn audit_candidate(
    candidate: &CollarAssembly,
    owners: &BTreeMap<BlockSide, Json>,
) -> Result<crate::complex_audit::ComplexAudit, RequestFailure> {
    let inventory = owners
        .iter()
        .map(|(side, row)| {
            row.field("feature")
                .and_then(Json::text)
                .map(|feature| (side.clone(), feature.to_owned()))
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| refusal(RefusalCode::LineageUnavailable, e))?;
    let audit = audit_complex(&candidate.blocks, &inventory).map_err(|e| {
        refusal(
            RefusalCode::CertificateNegative,
            format!("curved shell audit: {e}"),
        )
    })?;
    validate_geometric_certificates(&audit.blocks)?;
    if audit.boundary_components != 1 {
        return Err(refusal(
            RefusalCode::CertificateNegative,
            "curved treatment does not have one closed shell",
        ));
    }
    // Every replacement cell has to reproduce the structured chart proof;
    // strict local Jacobian positivity alone is not the collar coverage proof.
    for block in &candidate.constructed_blocks {
        if !audit
            .blocks
            .iter()
            .any(|b| &b.block_id == block && b.curved_band_certificate.is_some())
        {
            return Err(refusal(
                RefusalCode::CertificateIndeterminate,
                format!("stored curved chart is not certified: {block}"),
            ));
        }
    }
    Ok(audit)
}

fn candidate_geometry(
    operand: &Json,
    candidate: &CollarAssembly,
    incidence: &crate::incidence::Incidence,
    owners: BTreeMap<BlockSide, Json>,
) -> Result<Json, RequestFailure> {
    let mut geometry = object([
        (
            "schema",
            Json::String("audited_treated_block_complex_v1".into()),
        ),
        (
            "blocks",
            bracket_json::encode_blocks(candidate.blocks.clone()),
        ),
        ("topology", bracket_json::topology(incidence)),
        ("design_faces", Json::Array(owners.into_values().collect())),
    ]);
    if let (Ok(frame), Json::Object(fields)) = (operand.field("frame_origin_z_mm"), &mut geometry) {
        fields.insert("frame_origin_z_mm".into(), frame.clone());
    }
    crate::edge_treatment_complex::audit_treated_model(&geometry)
        .map_err(|e| refusal(RefusalCode::CertificateNegative, e))?;
    Ok(geometry)
}

fn construction_report(
    candidate: CollarAssembly,
    incidence: &crate::incidence::Incidence,
    size: &Q,
    fillet: bool,
    chain_id: String,
) -> Result<ConstructionReport, RequestFailure> {
    let interval = removed_volume_interval(&candidate.volume_charts, &size, fillet)?;
    let (change, bound) = report_interval(interval)?;
    let singular_sets = incidence
        .collapsed
        .iter()
        .map(|face| SingularSetRecord {
            block_id: face.side.block.clone(),
            parameter_equation: format!(
                "{}={}; certified curved-chart boundary collapse",
                ["u", "v", "w"][face.side.axis],
                u8::from(face.side.upper)
            ),
        })
        .collect();
    let approximate = !candidate.offset_error_bound.is_zero();
    let certificate = |name: &str, method: &str| CertificateRecord {
        name: name.into(),
        domain: "complete selected closed collar and its axial support".into(),
        method: method.into(),
        status: CertificateStatus::Valid,
        bound: None,
    };
    let mut certificates = vec![
        certificate("shell_incidence_and_face_lineage", "exact rational-map interface identity, closed shell and constructive source-face transfer"),
        certificate("geometric_map_orientation", "recomputed ruled/normal-chart polynomial identities and whole-span Bernstein positivity; declared polar boundary singularities"),
        certificate("corner_material_coverage", candidate.coverage_method),
    ];
    certificates.push(CertificateRecord {
        name: "signed_volume_change".into(), domain: "stored rational source/offset normal chart".into(),
        method: "exact Bernstein integral enclosure of q0+v*q1, meridional area/first moment and rational pi bounds".into(),
        status: CertificateStatus::Valid, bound: Some(bound),
    });
    Ok(ConstructionReport { chains: vec![ChainConstructionReport {
        chain_id, class: EdgeClass::C, curve_type: CurveType::RationalSpline,
        accuracy: if approximate { ConstructionAccuracy::CertifiedApproximation } else { ConstructionAccuracy::Exact },
        approximation_bound_mm: if approximate { Some(measure(&candidate.offset_error_bound)?) } else { None },
        approximation_method: approximate.then(|| "certified offset bound transported through the exact normal template with radial coefficient in [0,1]".into()),
        regularity: RegularityMode::Geometric, singular_sets, certificates,
        affected_blocks: candidate.affected_output_blocks,
        knot_closure_size: candidate.propagated_cut_count,
        signed_volume_change_mm3: change, signed_volume_error_bound_mm3: Some(bound),
    }] })
}

pub(crate) fn apply_closed_cap(
    request: &EdgeTreatmentRequest,
    blocks: &[BracketBlock],
    chain: &ClassifiedChain,
    resolved: &ResolvedDesignChain,
) -> Result<(Json, ConstructionReport), RequestFailure> {
    let (size, fillet, tolerance) = operation_parameters(request)?;
    let rows = source_rows(&request.operand)?;
    let operation = operation_id(&request.operand, &rows)?;
    let candidate = assemble_closed_collar(blocks, resolved, &size, fillet, &tolerance, &operation)
        .map_err(assembly_failure)?;
    let chain_id = format!(
        "{}|{}|piece:{}",
        chain.adjacent_design_faces[0], chain.adjacent_design_faces[1], chain.piece_index
    );
    let incidence = enumerate_faces(&candidate.blocks).map_err(|e| {
        refusal(
            RefusalCode::CertificateNegative,
            format!("curved candidate incidence: {e}"),
        )
    })?;
    let exterior = incidence.exterior.iter().cloned().collect();
    let owners = boundary_owners(&candidate, &rows, &exterior, &operation, &chain_id)?;
    let audit = audit_candidate(&candidate, &owners)?;
    let geometry = candidate_geometry(&request.operand, &candidate, &audit.incidence, owners)?;
    let report = construction_report(candidate, &audit.incidence, &size, fillet, chain_id)?;
    Ok((geometry, report))
}

fn assembly_failure(error: CollarAssemblyRefusal) -> RequestFailure {
    use CollarAssemblyRefusal as E;
    use CurvedBandRefusal as C;
    match error {
        E::Detection(reason) => refusal(
            RefusalCode::UnsupportedEdgeClass,
            format!("closed curved collar detection: {reason:?}"),
        ),
        E::Construction(C::Offset(e)) => request::offset_failure(e),
        E::Construction(C::Approximation(e)) => request::approximation_failure(e),
        E::Propagation(e) => closure_failure("curved collar", e),
        other => {
            let code = match &other {
                E::SizeExceedsLayer | E::OffsetOutsideCollar => RefusalCode::SizeExceedsLocalLimit,
                E::ArithmeticOverflow | E::Construction(C::ArithmeticOverflow) => {
                    RefusalCode::ArithmeticOverflow
                }
                E::OffsetSubdivisionUnresolved => RefusalCode::SectionPlannerRefused,
                E::OffsetJoinMismatch => RefusalCode::JunctionUnsupported {
                    kind: JunctionKind::UnsupportedCornerGeometry,
                },
                E::InvalidBoundaryTransfer => RefusalCode::LineageUnavailable,
                E::Construction(C::UnsupportedDegree | C::IrrationalAxialLength) => {
                    RefusalCode::UnsupportedEdgeClass
                }
                _ => RefusalCode::CertificateIndeterminate,
            };
            refusal(code, format!("closed curved collar: {other:?}"))
        }
    }
}
