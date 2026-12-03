//! Simultaneous mitred treatments around one Cartesian cap in a block-complex operand.
use super::*;
use crate::{
    bracket_json,
    complex_audit::audit_complex,
    edge_ops::{
        curved_volume::{measure, report_interval},
        local_edge_span::apply::{
            rewrite_face_row, treatment_face_row, validate_geometric_certificates,
        },
    },
    edge_treatment::{EdgeTreatment, RationalLength},
    edge_treatment_complex::{affine_bounds, treat_rectangular_cap},
    incidence::enumerate_faces,
};

pub(super) fn construct(
    request: &EdgeTreatmentRequest,
    cap_name: &str,
    chains: &[ClassifiedChain],
) -> Result<(Json, ConstructionReport), RequestFailure> {
    let unsupported = |e| failure(RefusalCode::UnsupportedEdgeClass, e);
    let arithmetic = |_| {
        failure(
            RefusalCode::ArithmeticOverflow,
            "cap dimension exceeds native integer storage",
        )
    };
    let q = |v: RationalMeasure| Q::new(v.numerator.into(), v.denominator.into());
    let (r, round) = match request.operation {
        EdgeOperation::Fillet { radius_mm } => (q(radius_mm), true),
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } if q(a) == q(b) => (q(a), false),
        _ => return Err(unsupported("complete cap chamfer requires equal setbacks")),
    };
    let blocks = bracket_json::decode_blocks(&request.operand).map_err(unsupported)?;
    let [base] = blocks.as_slice() else {
        return Err(unsupported(
            "complete rectangular perimeter requires one affine source cell",
        ));
    };
    let bounds = affine_bounds(base).map_err(unsupported)?;
    let rows = super::super::curved_cap::source_rows(&request.operand)?;
    let op_id = super::super::curved_cap::operation_id(&request.operand, &rows)?;
    let cap = rows
        .iter()
        .find_map(|(side, row)| {
            let origin = source(row).ok()?;
            (origin.name == cap_name && matches!(origin.role.as_str(), "cap_end" | "cap_start"))
                .then_some(side)
        })
        .ok_or_else(|| unsupported("selected design face must be an extrusion cap"))?;
    let widths = bounds.map(|[lo, hi]| Q::from_integer((i128::from(hi) - i128::from(lo)).into()));
    if widths.iter().enumerate().any(|(i, length)| {
        if i == cap.axis {
            length <= &r
        } else {
            length <= &(&r + &r)
        }
    }) {
        return Err(failure(
            RefusalCode::SizeExceedsLocalLimit,
            "cap treatment exhausts the extrusion depth or the inset rectangular section",
        ));
    }
    let size = RationalLength {
        numerator: i64::try_from(r.numer()).map_err(arithmetic)?,
        denominator: i64::try_from(r.denom()).map_err(arithmetic)?,
    };
    let edit = treat_rectangular_cap(
        &blocks,
        BTreeSet::from([base.id.as_str()]),
        cap.axis,
        cap.upper,
        if round {
            EdgeTreatment::Fillet { radius: size }
        } else {
            EdgeTreatment::Chamfer {
                setback_x: size,
                setback_y: size,
            }
        },
    )
    .map_err(|e| failure(RefusalCode::SectionPlannerRefused, e))?;
    let (_, spans) = edit
        .volumes
        .into_iter()
        .next()
        .ok_or_else(|| unsupported("missing cap spans"))?;
    let [support, band] = spans.as_slice() else {
        return Err(unsupported("unexpected cap span inventory"));
    };
    let incidence =
        enumerate_faces(&spans).map_err(|e| failure(RefusalCode::CertificateNegative, e))?;
    let mut faces = Vec::new();
    let mut inventory = Vec::new();
    let mut reports = Vec::new();
    for side in &incidence.exterior {
        let original = BlockSide {
            block: base.id.clone(),
            ..side.clone()
        };
        let row = rows
            .get(&original)
            .ok_or_else(|| failure(RefusalCode::LineageUnavailable, "missing original side"))?;
        let row = if side.block == band.id && side.axis != cap.axis {
            let wall = source(row).map_err(|e| failure(RefusalCode::LineageUnavailable, e))?;
            let chain = chains
                .iter()
                .find(|c| c.adjacent_design_faces.contains(&wall.name))
                .ok_or_else(|| unsupported("wall is not incident to the selected cap"))?;
            let chain_id = format!(
                "{}|{}|piece:{}",
                chain.adjacent_design_faces[0], chain.adjacent_design_faces[1], chain.piece_index
            );
            let length = &widths[3 - cap.axis - side.axis];
            reports.push(chain_report(
                &chain_id,
                &spans,
                length,
                &r,
                round.then_some((band, cap)),
            )?);
            treatment_face_row(side, &op_id, &chain_id)?
        } else {
            rewrite_face_row(row, side)?
        };
        inventory.push((
            side.clone(),
            row.field("feature")
                .and_then(Json::text)
                .map_err(unsupported)?
                .to_owned(),
        ));
        faces.push(row);
    }
    let audit = audit_complex(&spans, &inventory)
        .map_err(|e| failure(RefusalCode::CertificateNegative, e))?;
    if round {
        certify_round_band(band, cap)?;
        let regular = audit
            .blocks
            .iter()
            .find(|block| block.block_id == support.id)
            .ok_or_else(|| unsupported("missing cap support certificate"))?;
        validate_geometric_certificates(std::slice::from_ref(regular))?;
    } else {
        validate_geometric_certificates(&audit.blocks)?;
    }
    if audit.boundary_components != 1 || reports.len() != chains.len() {
        return Err(failure(
            RefusalCode::CertificateNegative,
            "cap shell or treatment inventory mismatch",
        ));
    }
    let mut model = object([
        (
            "schema",
            Json::String("audited_treated_block_complex_v1".into()),
        ),
        ("blocks", bracket_json::encode_blocks(spans)),
        ("topology", bracket_json::topology(&incidence)),
        ("design_faces", Json::Array(faces)),
    ]);
    if let (Ok(frame), Json::Object(fields)) =
        (request.operand.field("frame_origin_z_mm"), &mut model)
    {
        fields.insert("frame_origin_z_mm".into(), frame.clone());
    }
    Ok((model, ConstructionReport { chains: reports }))
}

/// The band consists of nested nonempty rectangular sections, with positive
/// weights and a strictly monotone physical height away from the cap. The
/// quarter-circle turns tangent to the cap, where the axial Jacobian vanishes.
/// Check the stored map has exactly that simple zero and no further zeros.
fn certify_round_band(band: &BracketBlock, cap: &BlockSide) -> Result<(), RequestFailure> {
    let bad = |msg| failure(RefusalCode::CertificateIndeterminate, msg);
    let (degrees, coefficients) = crate::exact::tensor_jacobian::homogeneous_jacobian_coefficients(
        band.degrees,
        &band.controls,
    )
    .map_err(bad)?;
    let (_, quotient) = crate::exact::polynomial::divide_tensor_bernstein_boundary(
        degrees,
        &coefficients,
        cap.axis,
        cap.upper,
    )
    .map_err(bad)?;
    if quotient.iter().any(|q| q <= &Q::zero()) {
        return Err(bad(
            "cap fillet Jacobian quotient lacks a strict positive enclosure",
        ));
    }
    Ok(())
}

fn chain_report(
    chain_id: &str,
    spans: &[BracketBlock],
    length: &Q,
    r: &Q,
    round: Option<(&BracketBlock, &BlockSide)>,
) -> Result<ChainConstructionReport, RequestFailure> {
    // At each height the removed area owned by one edge is L*x - x²,
    // where x is the cap inset. Integrate over the linear or circular profile.
    let (change, error, singular_sets, method) = if let Some((band, cap)) = round {
        let volume = |pi: Q| {
            let area = r * r * (Q::from_integer(1.into()) - &pi / Q::from_integer(4.into()));
            let square = r * r * r * (Q::new(5.into(), 3.into()) - pi / Q::from_integer(2.into()));
            length * area - square
        };
        let (lo, hi) = crate::exact::integration::pi_interval();
        // L > 2r, so removed volume decreases with pi.
        let (change, error) = report_interval((volume(hi), volume(lo)))?;
        let singular = SingularSetRecord {
            block_id: band.id.clone(),
            parameter_equation: format!("{}={}", ["u", "v", "w"][cap.axis], u8::from(cap.upper)),
        };
        (change, Some(error), vec![singular], "nested rectangular sections at circular inset, exact shell incidence, positive stored Jacobian quotient off the cap")
    } else {
        let delta =
            -length * r * r / Q::from_integer(2.into()) + r * r * r / Q::from_integer(3.into());
        (measure(&delta)?, None, vec![], "positive nested rectangular sections at linear inset, exact shell incidence, strict stored Jacobian")
    };
    let proof = CertificateRecord {
        name: "rectangular_cap_mitres".into(),
        domain: "complete rectangular sections of the support and mitred treatment band".into(),
        method: method.into(),
        status: CertificateStatus::Valid,
        bound: None,
    };
    Ok(ChainConstructionReport {
        chain_id: chain_id.to_owned(),
        class: EdgeClass::C,
        curve_type: CurveType::Line,
        accuracy: ConstructionAccuracy::Exact,
        approximation_bound_mm: None,
        approximation_method: None,
        regularity: RegularityMode::Geometric,
        singular_sets,
        certificates: vec![proof],
        affected_blocks: spans.iter().map(|b| b.id.clone()).collect(),
        knot_closure_size: 0,
        signed_volume_change_mm3: change,
        signed_volume_error_bound_mm3: error,
    })
}
