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
    let arithmetic = || {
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
    let rows = super::super::curved_cap::source_rows(&request.operand)?;
    let op_id = super::super::curved_cap::operation_id(&request.operand, &rows)?;
    let mut caps = rows.iter().filter_map(|(side, row)| {
        let origin = source(row).ok()?;
        (origin.name == cap_name && matches!(origin.role.as_str(), "cap_end" | "cap_start"))
            .then_some(side)
    });
    let cap = caps
        .next()
        .ok_or_else(|| unsupported("selected design face must be an extrusion cap"))?;
    if caps.next().is_some() {
        return Err(unsupported(
            "complete rectangular perimeter requires one cap patch",
        ));
    }
    let base = blocks
        .iter()
        .find(|b| b.id == cap.block)
        .ok_or_else(|| unsupported("missing cap support"))?;
    // The local edit fixes the back trace. This is the only side where the
    // support may meet another volume; all four moving sides must be exterior.
    for axis in (0..3).filter(|a| *a != cap.axis) {
        for upper in [false, true] {
            if !rows.contains_key(&BlockSide {
                block: base.id.clone(),
                axis,
                upper,
            }) {
                return Err(unsupported("cap support has a lateral interface"));
            }
        }
    }
    let axes = (0..3)
        .find_map(|w| crate::edge_ops::cartesian_axes::CartesianAxes::layer(base, cap.axis, w))
        .ok_or_else(|| unsupported("cap support must be Cartesian affine"))?;
    let mut aligned = base.clone();
    for h in &mut aligned.controls {
        *h = axes.local_point(*h).ok_or_else(|| arithmetic())?;
    }
    let (local, bounds, scale) = integral_support(&aligned)?;
    // Positive weights put each unchanged volume in the convex hull of its
    // controls. Separate that hull from the new treatment by the fixed back
    // plane. Exact incidence checks the common trace on that plane.
    let back = i128::from(bounds[cap.axis][usize::from(!cap.upper)]);
    for block in blocks.iter().filter(|b| b.id != cap.block) {
        if block.controls.iter().any(|h| {
            let from_plane = i128::from(axes.sign[cap.axis])
                * i128::from(h[axes.world[cap.axis]])
                * i128::from(scale)
                - back * i128::from(h[3]);
            if cap.upper {
                from_plane > 0
            } else {
                from_plane < 0
            }
        }) {
            return Err(failure(
                RefusalCode::InteractionWithFeature,
                "another volume reaches inside the cap support",
            ));
        }
    }
    let widths =
        bounds.map(|[lo, hi]| Q::new((i128::from(hi) - i128::from(lo)).into(), scale.into()));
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
    let local_size = &r * Q::from_integer(scale.into());
    let size = RationalLength {
        numerator: i64::try_from(local_size.numer()).map_err(|_| arithmetic())?,
        denominator: i64::try_from(local_size.denom()).map_err(|_| arithmetic())?,
    };
    let edit = treat_rectangular_cap(
        std::slice::from_ref(&local),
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
    let (_, mut spans) = edit
        .volumes
        .into_iter()
        .next()
        .ok_or_else(|| unsupported("missing cap spans"))?;
    for span in &mut spans {
        for point in &mut span.controls {
            *point = axes.world_point(*point).ok_or_else(|| arithmetic())?;
            point[3] = point[3].checked_mul(scale).ok_or_else(|| {
                failure(
                    RefusalCode::ArithmeticOverflow,
                    "cap weight exceeds native integer storage",
                )
            })?;
        }
    }
    let [support, band] = spans.as_slice() else {
        return Err(unsupported("unexpected cap span inventory"));
    };
    let mut output = Vec::with_capacity(blocks.len() + 1);
    for block in &blocks {
        if block.id == base.id {
            output.extend_from_slice(&spans);
        } else {
            output.push(block.clone());
        }
    }
    let incidence =
        enumerate_faces(&output).map_err(|e| failure(RefusalCode::CertificateNegative, e))?;
    let previous =
        enumerate_faces(&blocks).map_err(|e| failure(RefusalCode::CertificateNegative, e))?;
    if incidence.interfaces.len() != previous.interfaces.len() + 1 {
        return Err(failure(
            RefusalCode::CertificateNegative,
            "cap support lost an interface",
        ));
    }
    let mut faces = Vec::new();
    let mut inventory = Vec::new();
    let mut reports = Vec::new();
    for side in &incidence.exterior {
        let original = BlockSide {
            block: if side.block == support.id || side.block == band.id {
                base.id.clone()
            } else {
                side.block.clone()
            },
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
                spans.iter().map(|b| b.id.clone()).collect(),
                length,
                &r,
                true,
                round.then_some((band.id.as_str(), cap)),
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
    let audit = audit_complex(&output, &inventory)
        .map_err(|e| failure(RefusalCode::CertificateNegative, e))?;
    validate_geometric_certificates(&audit.blocks)?;
    if round
        && !audit.blocks.iter().any(|block| {
            block.block_id == band.id
                && block
                    .rectangular_band_singularity
                    .as_ref()
                    .is_some_and(|singular| {
                        singular.axis == cap.axis && singular.upper == cap.upper
                    })
        })
    {
        return Err(failure(
            RefusalCode::CertificateIndeterminate,
            "cap fillet did not certify the declared simple axial boundary zero",
        ));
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
        ("blocks", bracket_json::encode_blocks(output)),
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

/// The integer-box constructor can also operate in homogeneous length units.
/// A fractional prior setback makes an otherwise affine support nonintegral.
fn integral_support(
    base: &BracketBlock,
) -> Result<(BracketBlock, [[i64; 2]; 3], i64), RequestFailure> {
    if let Ok(bounds) = affine_bounds(base) {
        return Ok((base.clone(), bounds, 1));
    }
    let scale = base.controls.first().map_or(0, |p| p[3]);
    if scale <= 0 || base.controls.iter().any(|p| p[3] != scale) {
        return Err(failure(
            RefusalCode::UnsupportedEdgeClass,
            "cap support must be Cartesian affine",
        ));
    }
    let mut local = base.clone();
    for p in &mut local.controls {
        p[3] = 1;
    }
    let bounds =
        affine_bounds(&local).map_err(|e| failure(RefusalCode::UnsupportedEdgeClass, e))?;
    Ok((local, bounds, scale))
}

pub(super) fn chain_report(
    chain_id: &str,
    affected_blocks: Vec<String>,
    length: &Q,
    r: &Q,
    mitred: bool,
    round: Option<(&str, &BlockSide)>,
) -> Result<ChainConstructionReport, RequestFailure> {
    // A single strip has area L*x. When all four edges are treated,
    // each owns L*x - x² after accounting for the shared mitres.
    let overlap = if mitred { r * r * r } else { Q::zero() };
    let (change, error, singular_sets, method) = if let Some((band, cap)) = round {
        let volume = |pi: Q| {
            let area = r * r * (Q::from_integer(1.into()) - &pi / Q::from_integer(4.into()));
            let square = &overlap * (Q::new(5.into(), 3.into()) - pi / Q::from_integer(2.into()));
            length * area - square
        };
        let (lo, hi) = crate::exact::integration::pi_interval();
        // For mitres L > 2r; without mitres the overlap term vanishes.
        // In both cases the removed volume decreases with pi.
        let (change, error) = report_interval((volume(hi), volume(lo)))?;
        let singular = SingularSetRecord {
            block_id: band.to_owned(),
            parameter_equation: format!("{}={}", ["u", "v", "w"][cap.axis], u8::from(cap.upper)),
        };
        (change, Some(error), vec![singular], "nested rectangular sections at circular inset, exact shell incidence, positive stored Jacobian quotient off the cap")
    } else {
        let delta =
            -length * r * r / Q::from_integer(2.into()) + overlap / Q::from_integer(3.into());
        (measure(&delta)?, None, vec![], "positive nested rectangular sections at linear inset, exact shell incidence, strict stored Jacobian")
    };
    let proof = CertificateRecord {
        name: if mitred {
            "rectangular_cap_mitres"
        } else {
            "rectangular_cap_single_edge"
        }
        .into(),
        domain: if mitred {
            "complete rectangular sections of the support and mitred treatment band"
        } else {
            "complete rectangular sections of the support and single-wall treatment band"
        }
        .into(),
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
        affected_blocks,
        knot_closure_size: 0,
        signed_volume_change_mm3: change,
        signed_volume_error_bound_mm3: error,
    })
}

#[cfg(test)]
#[path = "placed_spline_stock_tests.rs"]
mod placed_spline_stock_tests;
