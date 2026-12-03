//! A straight chamfer crossing a prism interface parallel to its cap.
//! Both existing rectangular sections are reparameterized on their shared
//! rail. Their union loses exactly the requested triangular sweep.

use super::{
    apply::{refusal, treatment_face_row, validate_geometric_certificates},
    selection::BlockEdgeSpan,
};
use crate::{
    bracket::BracketBlock,
    bracket_json,
    complex_audit::audit_complex,
    edge_ops::{curved_volume::measure, request::RequestFailure, *},
    exact::{
        polynomial::rational_sqrt,
        vector::{dot3_q, encode_homogeneous_q},
    },
    incidence::{enumerate_faces, BlockSide},
    json::{object, Json},
};
use num_rational::BigRational as Q;
use num_traits::{One, Zero};
use std::collections::BTreeMap;

type Point = [Q; 3];
fn bit(axis: usize) -> usize {
    1 << (2 - axis)
}
fn delta(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|i| &a[i] - &b[i])
}

/// Full control-net identity for an affine, orthogonal coordinate frame.
fn rectangle(block: &BracketBlock) -> Option<Vec<Point>> {
    if block.degrees != [1, 1, 1] || block.controls.len() != 8 {
        return None;
    }
    let weight = block.controls[0][3];
    if weight <= 0 || block.controls.iter().any(|h| h[3] != weight) {
        return None;
    }
    let points: Vec<Point> = block
        .controls
        .iter()
        .map(|h| std::array::from_fn(|i| Q::new(h[i].into(), weight.into())))
        .collect();
    let axes: [Point; 3] = std::array::from_fn(|axis| delta(&points[bit(axis)], &points[0]));
    for axis in 0..3 {
        if dot3_q(&axes[axis], &axes[axis]).is_zero()
            || (0..axis).any(|k| !dot3_q(&axes[axis], &axes[k]).is_zero())
        {
            return None;
        }
    }
    if (0..8).any(|i| {
        (0..3).any(|k| {
            points[i][k]
                != &points[0][k]
                    + (0..3)
                        .filter(|a| i & bit(*a) != 0)
                        .map(|a| &axes[a][k])
                        .sum::<Q>()
        })
    }) {
        return None;
    }
    Some(points)
}

fn encode(block: &mut BracketBlock, points: &[Point]) -> Result<(), RequestFailure> {
    let net: Vec<_> = points
        .iter()
        .map(|[x, y, z]| [x.clone(), y.clone(), z.clone(), Q::one()])
        .collect();
    block.controls =
        encode_homogeneous_q(&net).map_err(|e| refusal(RefusalCode::ArithmeticOverflow, e))?;
    Ok(())
}

pub(super) fn apply(
    operand: &Json,
    blocks: &[BracketBlock],
    top: usize,
    span: &BlockEdgeSpan,
    operation: &EdgeOperation,
    rows: &BTreeMap<BlockSide, Json>,
    operation_id: &str,
    chain_id: &str,
) -> Result<Option<(Json, ConstructionReport)>, RequestFailure> {
    let EdgeOperation::Chamfer {
        setback_first_mm: a,
        setback_second_mm: b,
    } = operation
    else {
        return Ok(None);
    };
    let size = Q::new(a.numerator.into(), a.denominator.into());
    if size != Q::new(b.numerator.into(), b.denominator.into()) || size <= Q::zero() {
        return Ok(None);
    }
    let (cap, wall) = if span.fixed_sides[0].axis == 2 {
        (&span.fixed_sides[0], &span.fixed_sides[1])
    } else {
        (&span.fixed_sides[1], &span.fixed_sides[0])
    };
    if cap.axis != 2 {
        return Ok(None);
    }
    let inc = enumerate_faces(blocks).map_err(|e| refusal(RefusalCode::CertificateNegative, e))?;
    let base = BlockSide {
        upper: !cap.upper,
        ..cap.clone()
    };
    let support = inc.interfaces.iter().find_map(|i| {
        if i.first == base {
            Some(&i.second)
        } else if i.second == base {
            Some(&i.first)
        } else {
            None
        }
    });
    let Some(support) = support else {
        return Ok(None);
    };
    let Some(lower) = blocks.iter().position(|b| b.id == support.block) else {
        return Ok(None);
    };
    let Some(pair) = retarget(
        &blocks[top],
        &blocks[lower],
        span,
        cap,
        wall,
        support,
        &size,
    ) else {
        return Ok(None);
    };
    let wall_lineage = |side: &BlockSide| rows.get(side).and_then(|r| r.field("lineage").ok());
    if wall_lineage(wall).is_none() || wall_lineage(wall) != wall_lineage(&pair.supporting_wall) {
        return Ok(None);
    }
    let mut candidate = blocks.to_vec();
    encode(&mut candidate[top], &pair.upper_points)?;
    encode(&mut candidate[lower], &pair.lower_points)?;
    let next =
        enumerate_faces(&candidate).map_err(|e| refusal(RefusalCode::CertificateNegative, e))?;
    // Any other interface incident on a moved control must still have the
    // identical neighbor, orientation and map. Only exterior traces can move.
    if inc != next {
        return Ok(None);
    }
    let mut owners = rows.clone();
    owners.insert(
        wall.clone(),
        treatment_face_row(wall, operation_id, chain_id)?,
    );
    let geometry = audited_geometry(operand, candidate, &next, owners)?;
    Ok(Some((
        geometry,
        report(chain_id, &blocks[top], &blocks[lower], &size, pair.length)?,
    )))
}

struct RetargetedPair {
    upper_points: Vec<Point>,
    lower_points: Vec<Point>,
    supporting_wall: BlockSide,
    length: Q,
}

fn retarget(
    top_block: &BracketBlock,
    lower_block: &BracketBlock,
    span: &BlockEdgeSpan,
    cap: &BlockSide,
    wall: &BlockSide,
    support: &BlockSide,
    size: &Q,
) -> Option<RetargetedPair> {
    let (Some(mut upper_points), Some(mut lower_points)) =
        (rectangle(top_block), rectangle(lower_block))
    else {
        return None;
    };
    let corner = usize::from(cap.upper) * bit(cap.axis) + usize::from(wall.upper) * bit(wall.axis);
    let toward_wall_contact = delta(&upper_points[corner ^ bit(cap.axis)], &upper_points[corner]);
    let toward_cap_contact = delta(
        &upper_points[corner ^ bit(wall.axis)],
        &upper_points[corner],
    );
    let edge = delta(
        &upper_points[corner ^ bit(span.parameter_axis)],
        &upper_points[corner],
    );
    let (Some(depth), Some(width), Some(length)) = (
        rational_sqrt(&dot3_q(&toward_wall_contact, &toward_wall_contact)),
        rational_sqrt(&dot3_q(&toward_cap_contact, &toward_cap_contact)),
        rational_sqrt(&dot3_q(&edge, &edge)),
    ) else {
        return None;
    };
    if size < &depth || size >= &width {
        return None;
    }
    // The aligned orthogonal neighbor shares the whole base. Identify its
    // wall rail using exact interface endpoints, then verify the direction
    // and available distance across the neighbor at both ends.
    let mut lower_wall_ends = Vec::new();
    for i in [corner, corner ^ bit(span.parameter_axis)] {
        let j = i ^ bit(cap.axis);
        let Some(k) = lower_points.iter().position(|p| p == &upper_points[j]) else {
            return None;
        };
        lower_wall_ends.push(k);
        let lower_step = delta(&lower_points[k ^ bit(support.axis)], &lower_points[k]);
        let ratio = dot3_q(&lower_step, &toward_wall_contact) / (&depth * &depth);
        if ratio <= Q::zero()
            || (0..3).any(|d| lower_step[d] != &ratio * &toward_wall_contact[d])
            || *size >= &depth * (Q::one() + ratio)
        {
            return None;
        }
        let origin = upper_points[i].clone();
        let lower_contact =
            std::array::from_fn(|d| &origin[d] + size * &toward_wall_contact[d] / &depth);
        upper_points[i] =
            std::array::from_fn(|d| &origin[d] + size * &toward_cap_contact[d] / &width);
        upper_points[j] = lower_contact.clone();
        lower_points[k] = lower_contact;
    }
    let wall_axis = (0..3).find(|axis| {
        *axis != support.axis && (lower_wall_ends[0] ^ lower_wall_ends[1]) & bit(*axis) == 0
    })?;
    let supporting_wall = BlockSide {
        block: support.block.clone(),
        axis: wall_axis,
        upper: lower_wall_ends[0] & bit(wall_axis) != 0,
    };
    Some(RetargetedPair {
        upper_points,
        lower_points,
        supporting_wall,
        length,
    })
}

fn audited_geometry(
    operand: &Json,
    candidate: Vec<BracketBlock>,
    next: &crate::incidence::Incidence,
    owners: BTreeMap<BlockSide, Json>,
) -> Result<Json, RequestFailure> {
    let inventory = owners
        .iter()
        .map(|(side, row)| {
            row.field("feature")?
                .text()
                .map(|s| (side.clone(), s.to_owned()))
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| refusal(RefusalCode::LineageUnavailable, e))?;
    let audit = audit_complex(&candidate, &inventory)
        .map_err(|e| refusal(RefusalCode::CertificateNegative, e))?;
    validate_geometric_certificates(&audit.blocks)?;
    let mut geometry = object([
        (
            "schema",
            Json::String("audited_treated_block_complex_v1".into()),
        ),
        ("blocks", bracket_json::encode_blocks(candidate)),
        ("topology", bracket_json::topology(next)),
        ("design_faces", Json::Array(owners.into_values().collect())),
    ]);
    if let (Ok(frame), Json::Object(f)) = (operand.field("frame_origin_z_mm"), &mut geometry) {
        f.insert("frame_origin_z_mm".into(), frame.clone());
    }
    crate::edge_treatment_complex::audit_treated_model(&geometry)
        .map_err(|e| refusal(RefusalCode::CertificateNegative, e))?;
    Ok(geometry)
}

fn report(
    chain_id: &str,
    top: &BracketBlock,
    lower: &BracketBlock,
    size: &Q,
    length: Q,
) -> Result<ConstructionReport, RequestFailure> {
    // In a section normal to the straight edge the retained rectangle is
    // clipped by the contact chord. The straight segment from the untouched
    // back corner of the common face to the wall contact divides that convex
    // pentagon into two convex quadrilaterals, with disjoint interiors.
    let certificate = |name: &str, method: &str| CertificateRecord {
        name: name.into(),
        method: method.into(),
        domain: "two orthogonal support prisms and their full common interface".into(),
        status: CertificateStatus::Valid,
        bound: None,
    };
    let certificates = vec![
        certificate("corner_material_coverage",
            "two convex quadrilateral sections partition the clipped rectangle along their common segment"),
        certificate("geometric_map_orientation", "exact spatial certificate on each stored prism"),
        certificate("shell_incidence_and_face_lineage", "unchanged whole-face incidence and explicit bevel ownership"),
        certificate("signed_volume_change", "right triangle area times common extrusion length"),
    ];
    let report = ChainConstructionReport {
        chain_id: chain_id.into(),
        class: EdgeClass::C,
        curve_type: CurveType::Line,
        accuracy: ConstructionAccuracy::Exact,
        approximation_bound_mm: None,
        approximation_method: None,
        regularity: RegularityMode::Geometric,
        singular_sets: Vec::new(),
        certificates,
        affected_blocks: vec![top.id.clone(), lower.id.clone()],
        knot_closure_size: 0,
        signed_volume_change_mm3: measure(&(-length * size * size / Q::from_integer(2.into())))?,
        signed_volume_error_bound_mm3: Some(measure(&Q::zero())?),
    };
    Ok(ConstructionReport {
        chains: vec![report],
    })
}
