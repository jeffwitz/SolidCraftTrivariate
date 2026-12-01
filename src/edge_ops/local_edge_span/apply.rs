//! Audited model assembly for the first exact cap-edge construction.

use std::collections::{BTreeMap, BTreeSet};

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};

use crate::{
    bracket::BracketBlock,
    bracket_json,
    complex_audit::{audit_complex, BlockRegularity},
    edge_ops::{
        CertificateRecord, CertificateStatus, ChainConstructionReport, ConstructionAccuracy,
        ConstructionReport, EdgeClass, EdgeOperation, RationalMeasure, RefusalCode, RegularityMode,
        SingularSetRecord,
    },
    incidence::{enumerate_faces, BlockSide},
    json::{object, Json},
    sketch_arrangement::LineageRole,
    spatial_certificate::{
        CertificateStatus as SpatialStatus, CollapsedGeometryStatus, CollapsedMapRegularity,
    },
};

use super::{cap_edge::construct_affine_cap_edge, selection::BlockEdgeSpan};
use crate::edge_ops::request::RequestFailure;

const VOLUME_DENOMINATOR: i128 = 1_000_000_000_000;

/// Apply one class-C or class-V treatment to a single affine prism block and
/// build the audited, lineage-preserving treated-model geometry. Other cells
/// in a multi-block operand are rejected until trace propagation across that
/// complex is part of the constructor.
pub(crate) fn apply_single_affine_cap_edge(
    operand: &Json,
    blocks: &[BracketBlock],
    span: &BlockEdgeSpan,
    adjacent_faces: &[String; 2],
    piece_index: usize,
    operation: &EdgeOperation,
    regularity: RegularityMode,
    class: EdgeClass,
) -> Result<(Json, ConstructionReport), RequestFailure> {
    if regularity == RegularityMode::Analysis {
        return Err(refusal(
            RefusalCode::AnalysisModeUnavailable,
            "the collapsed cap-edge tile is admitted for geometric CAD only; no field-space qualification exists",
        ));
    }
    if blocks.len() != 1 {
        return Err(refusal(
            RefusalCode::UnsupportedEdgeClass,
            "the exact cap-edge tile is currently qualified for one source block; conforming propagation across a multi-block operand is not yet implemented",
        ));
    }
    if piece_index != 0 {
        return Err(refusal(
            RefusalCode::HostIdentificationFailed,
            "the selected design-edge piece does not have a qualified source identity",
        ));
    }
    let block = &blocks[0];
    if block.id != span.block {
        return Err(refusal(
            RefusalCode::HostIdentificationFailed,
            "the resolved block span is absent from the native operand",
        ));
    }
    if !matches!(class, EdgeClass::C | EdgeClass::V)
        || (class == EdgeClass::V) != (span.parameter_axis == 2)
    {
        return Err(refusal(
            RefusalCode::UnsupportedEdgeClass,
            "the resolved span axes do not match the admitted cap or extrusion edge class",
        ));
    }
    let face_rows = operand
        .field("design_faces")
        .and_then(Json::items)
        .map_err(|_| {
            refusal(
                RefusalCode::LineageUnavailable,
                "design-face lineage is unavailable",
            )
        })?;
    let mut row_by_side = BTreeMap::<BlockSide, Json>::new();
    let mut source_faces = Vec::new();
    let mut used_operation_ids = BTreeSet::new();
    for row in face_rows {
        let row_block = row.field("block").and_then(Json::text).map_err(|_| {
            refusal(
                RefusalCode::LineageUnavailable,
                "a design-face row has no block identity",
            )
        })?;
        let side_name = row.field("side").and_then(Json::text).map_err(|_| {
            refusal(
                RefusalCode::LineageUnavailable,
                "a design-face row has no side identity",
            )
        })?;
        let feature = row.field("feature").and_then(Json::text).map_err(|_| {
            refusal(
                RefusalCode::LineageUnavailable,
                "a design-face row has no feature provenance",
            )
        })?;
        if let Ok(lineage) = row.field("lineage") {
            if let Ok(operation_id) = lineage.field("operation_id").and_then(Json::text) {
                used_operation_ids.insert(operation_id.to_owned());
            }
        }
        let side = parse_side(row_block, side_name).ok_or_else(|| {
            refusal(
                RefusalCode::LineageUnavailable,
                "a design-face side is not a canonical u/v/w boundary name",
            )
        })?;
        if side.block == block.id {
            if row_by_side.insert(side.clone(), row.clone()).is_some() {
                return Err(refusal(
                    RefusalCode::LineageUnavailable,
                    "the source block has duplicate design-face lineage rows",
                ));
            }
            source_faces.push((side, feature.to_owned()));
        }
    }
    if source_faces.len() != 6 {
        return Err(refusal(
            RefusalCode::LineageUnavailable,
            "the single-block cap-edge constructor requires all six source-face lineage records",
        ));
    }
    for lineage_id in existing_treatment_ids(operand) {
        used_operation_ids.insert(lineage_id);
    }
    let operation_id = next_operation_id(&used_operation_ids)?;
    let chain_id = format!(
        "{}|{}|piece:{}",
        adjacent_faces[0], adjacent_faces[1], piece_index
    );
    let construction =
        construct_affine_cap_edge(block, &source_faces, span, operation, &operation_id)
            .map_err(|error| map_constructor_refusal(error))?;

    let mut design_rows = Vec::with_capacity(construction.inherited_face_sources.len() + 1);
    for (candidate_side, source_side) in &construction.inherited_face_sources {
        let source_row = row_by_side.get(source_side).ok_or_else(|| {
            refusal(
                RefusalCode::LineageUnavailable,
                "a candidate boundary patch has no exact source design-face lineage",
            )
        })?;
        design_rows.push(rewrite_face_row(source_row, candidate_side)?);
    }
    design_rows.push(treatment_face_row(
        &construction.treatment_face,
        &operation_id,
        &chain_id,
    )?);
    let blocks_json = bracket_json::encode_blocks(construction.blocks.clone());
    let decoded =
        bracket_json::decode_blocks(&object([("blocks", blocks_json.clone())])).map_err(|_| {
            refusal(
                RefusalCode::CertificateNegative,
                "candidate block encoding failed its own decoder",
            )
        })?;
    let incidence = enumerate_faces(&decoded).map_err(|_| {
        refusal(
            RefusalCode::CertificateNegative,
            "the candidate block faces do not form an exact conforming complex",
        )
    })?;
    let design_face_inventory = design_rows
        .iter()
        .map(|row| {
            let block_id = row.field("block").and_then(Json::text).map_err(|_| {
                refusal(
                    RefusalCode::LineageUnavailable,
                    "candidate face has no block identity",
                )
            })?;
            let side_name = row.field("side").and_then(Json::text).map_err(|_| {
                refusal(
                    RefusalCode::LineageUnavailable,
                    "candidate face has no side identity",
                )
            })?;
            let feature = row.field("feature").and_then(Json::text).map_err(|_| {
                refusal(
                    RefusalCode::LineageUnavailable,
                    "candidate face has no feature identity",
                )
            })?;
            let side = parse_side(block_id, side_name).ok_or_else(|| {
                refusal(
                    RefusalCode::LineageUnavailable,
                    "candidate face side is malformed",
                )
            })?;
            Ok((side, feature.to_owned()))
        })
        .collect::<Result<Vec<_>, RequestFailure>>()?;
    let audit = audit_complex(&decoded, &design_face_inventory).map_err(|_| {
        refusal(
            RefusalCode::CertificateNegative,
            "the candidate failed the family-independent shell and interface audit",
        )
    })?;
    validate_geometric_certificates(&audit.blocks)?;
    if audit.boundary_components != 1 {
        return Err(refusal(
            RefusalCode::CertificateNegative,
            "the treated body does not have one closed boundary component",
        ));
    }
    let mut geometry = object([
        (
            "schema",
            Json::String("audited_treated_block_complex_v1".into()),
        ),
        ("blocks", blocks_json),
        ("topology", bracket_json::topology(&incidence)),
        ("design_faces", Json::Array(design_rows)),
    ]);
    if let Ok(frame) = operand.field("frame_origin_z_mm") {
        if let Json::Object(fields) = &mut geometry {
            fields.insert("frame_origin_z_mm".into(), frame.clone());
        }
    }
    crate::edge_treatment_complex::audit_treated_model(&geometry).map_err(|_| {
        refusal(
            RefusalCode::CertificateNegative,
            "the treated-model schema or design-face inventory failed re-audit",
        )
    })?;

    let (signed_volume_change_mm3, signed_volume_error_bound_mm3, volume_method) =
        signed_volume_change(
            construction.edge_length_mm,
            construction.edge_length_error_mm,
            construction.cross_section_scale_lower,
            construction.cross_section_scale_upper,
            operation,
        )?;
    let singular_sets = vec![SingularSetRecord {
        block_id: construction.treatment_face.block.clone(),
        parameter_equation: "rho=0; polar tile axis is the declared collapse rail".into(),
    }];
    let mut certificates = vec![
        CertificateRecord {
            name: "shell_incidence_and_face_lineage".into(),
            domain: "complete output boundary".into(),
            method:
                "exact block-face incidence, closed shell, and one-to-one source lineage transfer"
                    .into(),
            status: CertificateStatus::Valid,
            bound: None,
        },
        CertificateRecord {
            name: "geometric_map_orientation".into(),
            domain: "every output block outside its declared collapsed face".into(),
            method: "strict spatial certificates or collapsed-face Bernstein quotient certificates"
                .into(),
            status: CertificateStatus::Valid,
            bound: None,
        },
        CertificateRecord {
            name: "corner_material_coverage".into(),
            domain: "the exactly cut affine corner cell".into(),
            method: "isoparametric corner partition and exact radial profile tile".into(),
            status: CertificateStatus::Valid,
            bound: None,
        },
    ];
    if let Some(bound) = signed_volume_error_bound_mm3 {
        certificates.push(CertificateRecord {
            name: "signed_volume_change".into(),
            domain: "straight circular profile swept along the selected edge".into(),
            method: volume_method,
            status: CertificateStatus::Valid,
            bound: Some(bound),
        });
    }
    let report = ConstructionReport {
        chains: vec![ChainConstructionReport {
            chain_id,
            class,
            curve_type: crate::edge_ops::CurveType::Line,
            accuracy: if construction.approximation_bound_mm.is_some() {
                ConstructionAccuracy::CertifiedApproximation
            } else {
                ConstructionAccuracy::Exact
            },
            approximation_bound_mm: construction.approximation_bound_mm,
            approximation_method: construction.approximation_bound_mm.map(|_| {
                "dyadic contact parameters; per-coordinate endpoint error at most APPROX/4; positive-weight control-hull bound".into()
            }),
            regularity,
            singular_sets,
            certificates,
            affected_blocks: construction
                .blocks
                .iter()
                .map(|candidate| candidate.id.clone())
                .collect(),
            knot_closure_size: construction.cut_count,
            signed_volume_change_mm3,
            signed_volume_error_bound_mm3,
        }],
    };
    Ok((geometry, report))
}

fn validate_geometric_certificates(blocks: &[BlockRegularity]) -> Result<(), RequestFailure> {
    for block in blocks {
        match block.collapsed_face_count {
            0 if block.status == SpatialStatus::Valid => {}
            0 if block.status == SpatialStatus::Indeterminate => {
                return Err(refusal(
                    RefusalCode::CertificateIndeterminate,
                    format!(
                        "strict geometric certificate is indeterminate for block {}",
                        block.block_id
                    ),
                ));
            }
            0 => {
                return Err(refusal(
                    RefusalCode::CertificateNegative,
                    format!(
                        "strict geometric certificate is negative for block {}",
                        block.block_id
                    ),
                ));
            }
            1 => {
                let accepted = block
                    .collapsed_certificate
                    .as_ref()
                    .is_some_and(|certificate| {
                        certificate.geometric_validity
                            == CollapsedGeometryStatus::LocalOrientationValid
                            && matches!(
                                certificate.map_regularity,
                                CollapsedMapRegularity::StrictAwayFromFace {
                                    vanishing_order: 1,
                                    ..
                                }
                            )
                    });
                if !accepted {
                    return Err(refusal(
                        RefusalCode::CertificateIndeterminate,
                        format!(
                            "declared singular face is not geometrically qualified on block {}",
                            block.block_id
                        ),
                    ));
                }
            }
            _ => {
                return Err(refusal(
                    RefusalCode::CertificateNegative,
                    format!(
                        "more than one collapsed face occurs on block {}",
                        block.block_id
                    ),
                ));
            }
        }
    }
    Ok(())
}

fn parse_side(block: &str, name: &str) -> Option<BlockSide> {
    let bytes = name.as_bytes();
    if bytes.len() != 2 {
        return None;
    }
    let axis = match bytes[0] {
        b'u' => 0,
        b'v' => 1,
        b'w' => 2,
        _ => return None,
    };
    let upper = match bytes[1] {
        b'0' => false,
        b'1' => true,
        _ => return None,
    };
    Some(BlockSide {
        block: block.to_owned(),
        axis,
        upper,
    })
}

fn side_name(side: &BlockSide) -> Result<String, RequestFailure> {
    let axis = ["u", "v", "w"].get(side.axis).ok_or_else(|| {
        refusal(
            RefusalCode::LineageUnavailable,
            "candidate side axis is invalid",
        )
    })?;
    Ok(format!("{axis}{}", u8::from(side.upper)))
}

fn rewrite_face_row(source: &Json, candidate_side: &BlockSide) -> Result<Json, RequestFailure> {
    let Json::Object(mut fields) = source.clone() else {
        return Err(refusal(
            RefusalCode::LineageUnavailable,
            "source design-face row is not an object",
        ));
    };
    fields.insert("block".into(), Json::String(candidate_side.block.clone()));
    fields.insert("side".into(), Json::String(side_name(candidate_side)?));
    Ok(Json::Object(fields))
}

fn treatment_face_row(
    side: &BlockSide,
    operation_id: &str,
    chain_id: &str,
) -> Result<Json, RequestFailure> {
    Ok(object([
        ("block", Json::String(side.block.clone())),
        ("side", Json::String(side_name(side)?)),
        (
            "feature",
            Json::String(crate::edge_ops::request::design_face_name(
                operation_id,
                "treatment",
                Some(chain_id),
            )),
        ),
        (
            "lineage",
            object([
                ("operation_id", Json::String(operation_id.into())),
                ("role", Json::String(LineageRole::Treatment.as_str().into())),
                ("sketch_entity_id", Json::String(chain_id.into())),
            ]),
        ),
    ]))
}

fn next_operation_id(existing: &BTreeSet<String>) -> Result<String, RequestFailure> {
    let mut index = 1_u64;
    loop {
        let candidate = format!("edge-treatment-{index}");
        if !existing.contains(&candidate) {
            return Ok(candidate);
        }
        index = index.checked_add(1).ok_or_else(|| {
            refusal(
                RefusalCode::ArithmeticOverflow,
                "edge-treatment operation identity overflowed",
            )
        })?;
    }
}

fn existing_treatment_ids(model: &Json) -> Vec<String> {
    model
        .field("solidcraft_operand")
        .and_then(|history| history.field("operations"))
        .and_then(Json::items)
        .map(|operations| {
            operations
                .iter()
                .filter_map(|operation| operation.field("operation_id").ok()?.text().ok())
                .map(str::to_owned)
                .collect()
        })
        .unwrap_or_default()
}

fn signed_volume_change(
    edge_length: RationalMeasure,
    edge_length_error: RationalMeasure,
    cross_section_scale_lower: RationalMeasure,
    cross_section_scale_upper: RationalMeasure,
    operation: &EdgeOperation,
) -> Result<(RationalMeasure, Option<RationalMeasure>, String), RequestFailure> {
    if edge_length.numerator <= 0 || edge_length.denominator <= 0 {
        return Err(refusal(
            RefusalCode::ArithmeticOverflow,
            "edge length is not a positive rational",
        ));
    }
    if edge_length_error.numerator < 0
        || edge_length_error.denominator <= 0
        || cross_section_scale_lower.numerator <= 0
        || cross_section_scale_lower.denominator <= 0
        || cross_section_scale_upper.numerator < cross_section_scale_lower.numerator
        || cross_section_scale_upper.denominator != cross_section_scale_lower.denominator
    {
        return Err(refusal(
            RefusalCode::ArithmeticOverflow,
            "the certified frame or edge-length interval is malformed",
        ));
    }
    let length = big_rational(edge_length)?;
    let length_error = big_rational(edge_length_error)?;
    let length_lower = &length - &length_error;
    let length_upper = &length + &length_error;
    let scale_lower = big_rational(cross_section_scale_lower)?;
    let scale_upper = big_rational(cross_section_scale_upper)?;
    if length_lower <= BigRational::zero() || scale_upper < scale_lower {
        return Err(refusal(
            RefusalCode::ArithmeticOverflow,
            "the certified frame or edge-length interval is not positive",
        ));
    }
    let (area_lower, area_upper, method) = match operation {
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => {
            let first = big_rational(*setback_first_mm)?;
            let second = big_rational(*setback_second_mm)?;
            if first != second {
                return Err(refusal(
                    RefusalCode::UnsupportedEdgeClass,
                    "asymmetric chamfers are not yet qualified by the affine cap-edge tile",
                ));
            }
            let area = first * second / BigRational::from_integer(BigInt::from(2));
            (area.clone(), area, "rational triangular section")
        }
        EdgeOperation::Fillet { radius_mm } => {
            let radius = big_rational(*radius_mm)?;
            let radius_squared = &radius * &radius;
            let (pi_lower, pi_upper) = certified_pi_interval();
            let four = BigRational::from_integer(BigInt::from(4));
            let one = BigRational::one();
            (
                radius_squared.clone() * (one.clone() - pi_upper / four.clone()),
                radius_squared * (one - pi_lower / four),
                "rational pi interval for circular section",
            )
        }
    };
    let volume_lower = &length_lower * &scale_lower * &area_lower;
    let volume_upper = &length_upper * &scale_upper * &area_upper;
    let center = (&volume_lower + &volume_upper) / BigRational::from_integer(BigInt::from(2));
    let rounded = round_to_denominator(&center, VOLUME_DENOMINATOR)?;
    let error = (&rounded - &volume_lower)
        .abs()
        .max((&volume_upper - &rounded).abs());
    let bound = ceil_to_denominator(&error, VOLUME_DENOMINATOR)?;
    Ok((
        to_measure_exact(&(-rounded))?,
        Some(to_measure_exact(&bound)?),
        format!("{method}; outward edge-length and dyadic cross-section-scale intervals"),
    ))
}

fn certified_pi_interval() -> (BigRational, BigRational) {
    let (atan5_lower, atan5_upper) = arctan_interval(5, 24);
    let (atan239_lower, atan239_upper) = arctan_interval(239, 8);
    (
        BigRational::from_integer(BigInt::from(16)) * atan5_lower
            - BigRational::from_integer(BigInt::from(4)) * atan239_upper,
        BigRational::from_integer(BigInt::from(16)) * atan5_upper
            - BigRational::from_integer(BigInt::from(4)) * atan239_lower,
    )
}

fn arctan_interval(reciprocal: u32, even_last: u32) -> (BigRational, BigRational) {
    (
        arctan_partial(reciprocal, even_last - 1),
        arctan_partial(reciprocal, even_last),
    )
}

fn arctan_partial(reciprocal: u32, last: u32) -> BigRational {
    let mut sum = BigRational::zero();
    for index in 0..=last {
        let exponent = 2 * index + 1;
        let denominator = BigInt::from(reciprocal).pow(exponent) * BigInt::from(exponent);
        let term = BigRational::new(BigInt::one(), denominator);
        if index % 2 == 0 {
            sum += term;
        } else {
            sum -= term;
        }
    }
    sum
}

fn big_rational(value: RationalMeasure) -> Result<BigRational, RequestFailure> {
    if value.denominator <= 0 {
        return Err(refusal(
            RefusalCode::ArithmeticOverflow,
            "rational measure denominator must be positive",
        ));
    }
    Ok(BigRational::new(
        BigInt::from(value.numerator),
        BigInt::from(value.denominator),
    ))
}

fn round_to_denominator(
    value: &BigRational,
    denominator: i128,
) -> Result<BigRational, RequestFailure> {
    let denominator_big = BigInt::from(denominator);
    let scaled = value.numer() * &denominator_big;
    let (mut quotient, remainder) = scaled.div_rem(value.denom());
    if remainder.abs() * BigInt::from(2) >= *value.denom() {
        quotient += if scaled.is_negative() {
            -BigInt::one()
        } else {
            BigInt::one()
        };
    }
    Ok(BigRational::new(quotient, denominator_big))
}

fn ceil_to_denominator(
    value: &BigRational,
    denominator: i128,
) -> Result<BigRational, RequestFailure> {
    if value.is_negative() {
        return Err(refusal(
            RefusalCode::ArithmeticOverflow,
            "an absolute error bound became negative",
        ));
    }
    let scaled = value.numer() * BigInt::from(denominator);
    let quotient = scaled.div_ceil(value.denom());
    Ok(BigRational::new(quotient, BigInt::from(denominator)))
}

fn to_measure_exact(value: &BigRational) -> Result<RationalMeasure, RequestFailure> {
    Ok(RationalMeasure {
        numerator: value.numer().to_i128().ok_or_else(|| {
            refusal(
                RefusalCode::ArithmeticOverflow,
                "volume numerator exceeds the report range",
            )
        })?,
        denominator: value.denom().to_i128().ok_or_else(|| {
            refusal(
                RefusalCode::ArithmeticOverflow,
                "volume denominator exceeds the report range",
            )
        })?,
    })
}

fn map_constructor_refusal(error: super::cap_edge::CapEdgeRefusal) -> RequestFailure {
    use super::cap_edge::CapEdgeRefusal as E;
    match error {
        E::SizeExceedsLocalLimit => refusal(
            RefusalCode::SizeExceedsLocalLimit,
            "the requested setback exceeds the exact local corner cell",
        ),
        E::ArithmeticOverflow => refusal(
            RefusalCode::ArithmeticOverflow,
            "exact cap-edge construction exceeds the integer arithmetic range",
        ),
        E::MissingSourceFace => refusal(
            RefusalCode::LineageUnavailable,
            "a required source face has no design identity",
        ),
        E::OffsetNotCertifiable => refusal(
            RefusalCode::OffsetNotCertifiable,
            "the dyadic contact or frame enclosure could not be certified within the arithmetic budget",
        ),
        E::AsymmetricChamferUnavailable => refusal(
            RefusalCode::UnsupportedEdgeClass,
            "the exact affine cap-edge tile currently supports symmetric chamfers",
        ),
        E::UnsupportedAffineBlock | E::UnsupportedSpan | E::NonOrthogonalFrame => refusal(
            RefusalCode::UnsupportedEdgeClass,
            "the selected cap edge is outside the qualified affine orthogonal-span domain",
        ),
        E::CutPropagationFailed => refusal(
            RefusalCode::ClosureBudgetExceeded,
            "the exact isoparametric cut closure could not be constructed",
        ),
        E::ProfileConstructionFailed | E::TileConstructionFailed => refusal(
            RefusalCode::CertificateNegative,
            "the exact rational treatment profile or tile could not be constructed",
        ),
        E::InvalidCandidate => refusal(
            RefusalCode::CertificateNegative,
            "the constructed cap-edge candidate has an invalid boundary inventory",
        ),
    }
}

fn refusal(code: RefusalCode, explanation: impl Into<String>) -> RequestFailure {
    RequestFailure {
        code,
        details: crate::edge_ops::RefusalDetails {
            crease_chains: Vec::new(),
            measured_quantity: None,
            explanation: explanation.into(),
        },
    }
}
