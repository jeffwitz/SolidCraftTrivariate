//! Simultaneous mitred chamfers around one Cartesian cap in a block-complex operand.
use super::*;
use crate::{
    bracket_json,
    complex_audit::audit_complex,
    edge_ops::{
        curved_volume::measure,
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
    let EdgeOperation::Chamfer {
        setback_first_mm: a,
        setback_second_mm: b,
    } = request.operation
    else {
        return Err(unsupported(
            "the complete rectangular cap perimeter currently admits a symmetric chamfer",
        ));
    };
    let q = |v: RationalMeasure| Q::new(v.numerator.into(), v.denominator.into());
    let r = q(a);
    if r != q(b) {
        return Err(unsupported("complete cap chamfer requires equal setbacks"));
    }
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
            "cap chamfer exhausts the extrusion depth or the inset rectangular section",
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
        EdgeTreatment::Chamfer {
            setback_x: size,
            setback_y: size,
        },
    )
    .map_err(|e| failure(RefusalCode::SectionPlannerRefused, e))?;
    let (_, spans) = edit
        .volumes
        .into_iter()
        .next()
        .ok_or_else(|| unsupported("missing cap spans"))?;
    let [_, band] = spans.as_slice() else {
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
            reports.push(chain_report(&chain_id, &spans, length, &r)?);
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
    validate_geometric_certificates(&audit.blocks)?;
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

fn chain_report(
    chain_id: &str,
    spans: &[BracketBlock],
    length: &Q,
    r: &Q,
) -> Result<ChainConstructionReport, RequestFailure> {
    // At inset x each wall owns length*x minus its two half-mitres of
    // total area x^2. The inset varies linearly over height r.
    let delta = -length * r * r / Q::from_integer(2.into()) + r * r * r / Q::from_integer(3.into());
    let proof = CertificateRecord {
        name: "rectangular_cap_mitres".into(),
        domain: "complete rectangular sections of the support and mitred chamfer band".into(),
        method: "positive nested rectangular sections at linear inset, exact shell incidence, strict stored Jacobian".into(),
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
        singular_sets: vec![],
        certificates: vec![proof],
        affected_blocks: spans.iter().map(|b| b.id.clone()).collect(),
        knot_closure_size: 0,
        signed_volume_change_mm3: measure(&delta)?,
        signed_volume_error_bound_mm3: None,
    })
}
