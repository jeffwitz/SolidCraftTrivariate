//! Audited model assembly for the first exact cap-edge construction.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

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
    exact::vector::cross3_i128,
    incidence::{enumerate_faces, BlockSide, Interface},
    json::{object, Json},
    sketch_arrangement::LineageRole,
    spatial_certificate::{
        CertificateStatus as SpatialStatus, CollapsedGeometryStatus, CollapsedMapRegularity,
    },
};

use super::{
    cap_edge::{construct_affine_cap_edge, ContactRowReplacement},
    selection::BlockEdgeSpan,
};
use crate::{
    edge_ops::request::RequestFailure, local_edge_span_propagation::close_local_edge_span,
};

const VOLUME_DENOMINATOR: i128 = 1_000_000_000_000;

/// Apply one class-C or class-V treatment across a conforming block chain and
/// build audited, lineage-preserving geometry. A candidate is returned only
/// after shell, interface, provenance, and map-certificate audits pass.
pub(crate) fn apply_affine_cap_edge_spans(
    operand: &Json,
    blocks: &[BracketBlock],
    spans: &[BlockEdgeSpan],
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
    if spans.is_empty() {
        return Err(refusal(
            RefusalCode::UnsupportedEdgeClass,
            "the selected design-edge chain has no block-edge spans",
        ));
    }
    if piece_index != 0 {
        return Err(refusal(
            RefusalCode::HostIdentificationFailed,
            "the selected design-edge piece does not have a qualified source identity",
        ));
    }
    if !matches!(class, EdgeClass::C | EdgeClass::V)
        || spans
            .iter()
            .any(|span| (class == EdgeClass::V) != (span.parameter_axis == 2))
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
    let mut feature_by_side = BTreeMap::<BlockSide, String>::new();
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
        if row_by_side.insert(side.clone(), row.clone()).is_some() {
            return Err(refusal(
                RefusalCode::LineageUnavailable,
                "the source model has duplicate design-face lineage rows",
            ));
        }
        feature_by_side.insert(side, feature.to_owned());
    }
    for lineage_id in existing_treatment_ids(operand) {
        used_operation_ids.insert(lineage_id);
    }
    let operation_id = next_operation_id(&used_operation_ids)?;
    let chain_id = format!(
        "{}|{}|piece:{}",
        adjacent_faces[0], adjacent_faces[1], piece_index
    );
    let block_index = blocks
        .iter()
        .enumerate()
        .map(|(index, block)| (block.id.as_str(), index))
        .collect::<BTreeMap<_, _>>();
    let mut prepared = Vec::with_capacity(spans.len());
    let mut cuts = Vec::with_capacity(spans.len() * 2);
    let mut seen_sources = BTreeSet::new();
    let mut canonical_direction = None;
    for span in spans {
        let source_index = *block_index.get(span.block.as_str()).ok_or_else(|| {
            refusal(
                RefusalCode::HostIdentificationFailed,
                "a resolved block span is absent from the native operand",
            )
        })?;
        if !seen_sources.insert(source_index) {
            return Err(refusal(
                RefusalCode::UnsupportedEdgeClass,
                "the selected chain uses more than one edge span from the same source block",
            ));
        }
        let source_faces = feature_by_side
            .iter()
            .filter(|(side, _)| side.block == span.block)
            .map(|(side, feature)| (side.clone(), feature.clone()))
            .collect::<Vec<_>>();
        if let Some(missing) = span
            .fixed_sides
            .iter()
            .find(|required| !source_faces.iter().any(|(side, _)| side == *required))
        {
            return Err(refusal(
                RefusalCode::LineageUnavailable,
                format!(
                    "resolved span {} requires unowned side {}{}; owned sides are {:?}",
                    span.block,
                    if missing.axis == 0 {
                        'u'
                    } else if missing.axis == 1 {
                        'v'
                    } else {
                        'w'
                    },
                    if missing.upper { '1' } else { '0' },
                    source_faces
                        .iter()
                        .map(|(side, _)| (side.axis, side.upper))
                        .collect::<Vec<_>>()
                ),
            ));
        }
        let construction = construct_affine_cap_edge(
            &blocks[source_index],
            &source_faces,
            span,
            operation,
            &operation_id,
        )
        .map_err(map_constructor_refusal)?;
        let chain_direction = if span.increasing_follows_chain {
            construction.edge_vector
        } else {
            construction.edge_vector.map(|coordinate| -coordinate)
        };
        if let Some(direction) = canonical_direction {
            let cross = cross3_i128(direction, chain_direction).map_err(|_| {
                refusal(
                    RefusalCode::ArithmeticOverflow,
                    "edge direction comparison overflowed",
                )
            })?;
            if cross != [0; 3] {
                return Err(refusal(
                    RefusalCode::UnsupportedEdgeClass,
                    "the selected chain is not one straight physical edge",
                ));
            }
        } else {
            canonical_direction = Some(chain_direction);
        }
        // Seed the exact closure from one source span only. The incidence
        // graph transports these two transverse cuts across the complete
        // conforming chain; inserting a second, independently parameterized
        // pair on each span creates duplicate slivers at mapped interfaces.
        if prepared.is_empty() {
            for mut cut in construction.cut_requests.clone() {
                cut.block = source_index;
                cuts.push(cut);
            }
        }
        prepared.push((source_index, span.clone(), construction));
    }
    let closure_budget = blocks.len().saturating_mul(20).max(10_000);
    let mut plan = close_local_edge_span(blocks, &cuts, closure_budget).map_err(|error| {
        refusal(
            RefusalCode::CertificateNegative,
            format!("the global edge-span cut closure failed: {error:?}"),
        )
    })?;

    let mut removed_by_child = BTreeMap::<usize, usize>::new();
    for (prepared_index, (source_index, span, _)) in prepared.iter().enumerate() {
        let mut sides_by_child = BTreeMap::<usize, BTreeSet<(usize, bool)>>::new();
        for boundary in &plan.propagation.boundary_children {
            if boundary.source_block == *source_index {
                sides_by_child
                    .entry(boundary.child_block)
                    .or_default()
                    .insert((boundary.axis, boundary.upper));
            }
        }
        let [first, second] = &span.fixed_sides;
        let candidates = sides_by_child
            .iter()
            .filter(|(_, sides)| {
                sides.contains(&(first.axis, first.upper))
                    && sides.contains(&(second.axis, second.upper))
            })
            .map(|(child, _)| *child)
            .collect::<Vec<_>>();
        let [corner_child] = candidates.as_slice() else {
            return Err(refusal(
                RefusalCode::CertificateNegative,
                "the global edge-span cut closure did not produce one corner child per source span",
            ));
        };
        if removed_by_child
            .insert(*corner_child, prepared_index)
            .is_some()
        {
            return Err(refusal(
                RefusalCode::UnsupportedEdgeClass,
                "two selected spans share one corner child; a junction constructor is required",
            ));
        }
    }
    let mut corner_by_prepared = vec![None; prepared.len()];
    for (corner, prepared_index) in &removed_by_child {
        corner_by_prepared[*prepared_index] = Some(*corner);
    }
    let mut contact_edits = Vec::<(usize, ContactRowReplacement)>::new();
    for (prepared_index, (_, _, construction)) in prepared.iter().enumerate() {
        let seed = corner_by_prepared[prepared_index].ok_or_else(|| {
            refusal(
                RefusalCode::CertificateNegative,
                "a selected corner child is missing from the contact-row map",
            )
        })?;
        contact_edits.extend(
            construction
                .contact_replacements
                .iter()
                .cloned()
                .map(|row| (seed, row)),
        );
    }
    let mut tiles = prepared
        .iter()
        .map(|(_, _, construction)| construction.tile.clone())
        .collect::<Vec<_>>();
    recale_contact_controls(&mut plan.propagation.blocks, &mut tiles, &contact_edits)?;

    let mut remap = vec![None; plan.propagation.blocks.len()];
    let mut output_blocks =
        Vec::with_capacity(plan.propagation.blocks.len() + prepared.len() - removed_by_child.len());
    for (child_index, child) in plan.propagation.blocks.iter().enumerate() {
        if !removed_by_child.contains_key(&child_index) {
            remap[child_index] = Some(output_blocks.len());
            output_blocks.push(child.clone());
        }
    }
    for tile in &tiles {
        output_blocks.push(tile.clone());
    }

    let mut design_rows = Vec::new();
    for boundary in &plan.propagation.boundary_children {
        let source_block = blocks.get(boundary.source_block).ok_or_else(|| {
            refusal(
                RefusalCode::CertificateNegative,
                "the propagation map names a missing source block",
            )
        })?;
        let source_side = BlockSide {
            block: source_block.id.clone(),
            axis: boundary.axis,
            upper: boundary.upper,
        };
        if let Some(prepared_index) = removed_by_child.get(&boundary.child_block).copied() {
            let (_, span, construction) = &prepared[prepared_index];
            if boundary.axis == span.parameter_axis {
                let tile_upper = boundary.upper != construction.edge_start_upper;
                let tile_side = BlockSide {
                    block: construction.tile.id.clone(),
                    axis: 2,
                    upper: tile_upper,
                };
                if let Some(source_row) = row_by_side.get(&source_side) {
                    design_rows.push(rewrite_face_row(source_row, &tile_side)?);
                }
            }
            continue;
        }
        let output_index = remap
            .get(boundary.child_block)
            .and_then(|index| *index)
            .ok_or_else(|| {
                refusal(
                    RefusalCode::CertificateNegative,
                    "a non-corner child is missing from the output block map",
                )
            })?;
        let child_side = BlockSide {
            block: output_blocks[output_index].id.clone(),
            axis: boundary.axis,
            upper: boundary.upper,
        };
        if let Some(source_row) = row_by_side.get(&source_side) {
            design_rows.push(rewrite_face_row(source_row, &child_side)?);
        }
    }
    for (_, _, construction) in &prepared {
        design_rows.push(treatment_face_row(
            &construction.treatment_face,
            &operation_id,
            &chain_id,
        )?);
    }
    let blocks_json = bracket_json::encode_blocks(output_blocks.clone());
    let decoded =
        bracket_json::decode_blocks(&object([("blocks", blocks_json.clone())])).map_err(|_| {
            refusal(
                RefusalCode::CertificateNegative,
                "candidate block encoding failed its own decoder",
            )
        })?;
    let incidence = enumerate_faces(&decoded).map_err(|error| {
        let isolated_block = decoded
            .iter()
            .find(|block| enumerate_faces(std::slice::from_ref(*block)) == Err(error));
        refusal(
            RefusalCode::CertificateNegative,
            format!(
                "candidate block faces are not exactly conforming: {error}{}",
                isolated_block
                    .map(|block| { format!(" in isolated block {}", block.id) })
                    .unwrap_or_default()
            ),
        )
    })?;
    let mut design_face_inventory = design_rows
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
    let expected_sides = incidence.exterior.iter().cloned().collect::<BTreeSet<_>>();
    let actual_sides = design_face_inventory
        .iter()
        .map(|(side, _)| side.clone())
        .collect::<BTreeSet<_>>();
    let unowned_sides = expected_sides
        .difference(&actual_sides)
        .cloned()
        .collect::<Vec<_>>();
    for new_side in unowned_sides {
        // A cut closure can expose terminal faces where the replaced corner
        // child met an unselected boundary. These faces are created by this
        // treatment operation and therefore inherit its lineage.
        let row = treatment_face_row(&new_side, &operation_id, &chain_id)?;
        let feature = row
            .field("feature")
            .and_then(Json::text)
            .map_err(|_| {
                refusal(
                    RefusalCode::LineageUnavailable,
                    "new treatment boundary has no feature identity",
                )
            })?
            .to_owned();
        design_rows.push(row);
        design_face_inventory.push((new_side, feature));
    }
    let audit = audit_complex(&decoded, &design_face_inventory).map_err(|error| {
        refusal(
            RefusalCode::CertificateNegative,
            format!(
                "the candidate failed the family-independent shell and interface audit: {error:?}"
            ),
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

    let mut total_volume_change = BigRational::zero();
    let mut total_volume_error = BigRational::zero();
    let mut volume_method = String::new();
    let mut approximation_bound = None::<BigRational>;
    let mut singular_sets = Vec::with_capacity(prepared.len());
    let mut affected_blocks = BTreeSet::new();
    for (source_index, _, construction) in &prepared {
        let (change, error_bound, method) = signed_volume_change(
            construction.edge_length_mm,
            construction.edge_length_error_mm,
            construction.cross_section_scale_lower,
            construction.cross_section_scale_upper,
            operation,
        )?;
        total_volume_change += big_rational(change)?;
        if let Some(error_bound) = error_bound {
            total_volume_error += big_rational(error_bound)?;
        }
        if volume_method.is_empty() {
            volume_method = method;
        }
        if let Some(bound) = construction.approximation_bound_mm {
            let bound = big_rational(bound)?;
            approximation_bound = Some(
                approximation_bound
                    .map(|current| current.max(bound.clone()))
                    .unwrap_or(bound),
            );
        }
        singular_sets.push(SingularSetRecord {
            block_id: construction.treatment_face.block.clone(),
            parameter_equation: "rho=0; polar tile axis is the declared collapse rail".into(),
        });
        let source = &blocks[*source_index];
        if let Some((_, children)) = plan
            .propagation
            .source_to_children
            .iter()
            .find(|(source_id, _)| source_id == &source.id)
        {
            affected_blocks.extend(children.iter().cloned());
        }
        affected_blocks.insert(construction.tile.id.clone());
    }
    let signed_volume_change_mm3 = to_measure_exact(&total_volume_change)?;
    let signed_volume_error_bound_mm3 = Some(to_measure_exact(&total_volume_error)?);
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
            domain: "each corner child of the selected multi-block chain".into(),
            method: "one global isoparametric cut closure, copied contact rows, and exact radial profile tiles".into(),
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
            accuracy: if approximation_bound.is_some() {
                ConstructionAccuracy::CertifiedApproximation
            } else {
                ConstructionAccuracy::Exact
            },
            approximation_bound_mm: approximation_bound
                .as_ref()
                .map(to_measure_exact)
                .transpose()?,
            approximation_method: approximation_bound.as_ref().map(|_| {
                "dyadic contact parameters; per-coordinate endpoint error at most APPROX/4; positive-weight control-hull bound".into()
            }),
            regularity,
            singular_sets,
            certificates,
            affected_blocks: affected_blocks.into_iter().collect(),
            knot_closure_size: plan.propagation.propagated_cut_count,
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
                        "strict geometric certificate is negative for block {} ({:?}, lower bound {:?}, reason {:?})",
                        block.block_id, block.status, block.determinant_lower_bound_mm3, block.reason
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

fn recale_contact_controls(
    blocks: &mut [BracketBlock],
    tiles: &mut [BracketBlock],
    replacement_rows: &[(usize, ContactRowReplacement)],
) -> Result<(), RequestFailure> {
    let mut common_scale = BigInt::one();
    for (seed_block, row) in replacement_rows {
        if row.indices.len() < 2 || row.target_controls.len() != row.indices.len() {
            return Err(refusal(
                RefusalCode::CertificateNegative,
                "contact-row control indices and endpoints do not agree",
            ));
        }
        let seed = blocks.get(*seed_block).ok_or_else(|| {
            refusal(
                RefusalCode::CertificateNegative,
                "contact row refers to a missing cut-closure child",
            )
        })?;
        for (&index, &target) in row.indices.iter().zip(&row.target_controls) {
            let source = seed.controls.get(control_index(index)).ok_or_else(|| {
                refusal(
                    RefusalCode::CertificateNegative,
                    "contact-row index is outside the cut-closure child net",
                )
            })?;
            if source[3] <= 0 || target[3] <= 0 {
                return Err(refusal(
                    RefusalCode::CertificateNegative,
                    "contact-row replacement contains a nonpositive homogeneous weight",
                ));
            }
            let source_point = rational_point(*source)?;
            let target_point = rational_point(target)?;
            let displacement: [BigRational; 3] =
                std::array::from_fn(|axis| &target_point[axis] - &source_point[axis]);
            for component in &displacement {
                common_scale = common_scale.lcm(component.denom());
            }
        }
    }
    for block in blocks.iter_mut() {
        for control in &mut block.controls {
            if control[3] <= 0 {
                return Err(refusal(
                    RefusalCode::CertificateNegative,
                    "the global cut closure produced a nonpositive control weight",
                ));
            }
            let weight = BigInt::from(control[3]) * &common_scale;
            for axis in 0..3 {
                control[axis] = (BigInt::from(control[axis]) * &common_scale)
                    .to_i64()
                    .ok_or_else(|| {
                        refusal(
                            RefusalCode::ArithmeticOverflow,
                            "common homogeneous gauge exceeded the stored coefficient range",
                        )
                    })?;
            }
            control[3] = weight.to_i64().ok_or_else(|| {
                refusal(
                    RefusalCode::ArithmeticOverflow,
                    "common homogeneous gauge exceeded the stored coefficient range",
                )
            })?;
        }
    }
    for tile in tiles.iter_mut() {
        for control in &mut tile.controls {
            for value in control.iter_mut() {
                *value = (BigInt::from(*value) * &common_scale)
                    .to_i64()
                    .ok_or_else(|| {
                        refusal(
                            RefusalCode::ArithmeticOverflow,
                            "common homogeneous gauge exceeded the stored tile coefficient range",
                        )
                    })?;
            }
        }
    }

    // Transport each row over exact interface orientations. Coordinate-only
    // matching can move unrelated controls when a complex has coincident
    // vertices or repeated boundary points.
    let incidence = enumerate_faces(blocks).map_err(|error| {
        refusal(
            RefusalCode::CertificateNegative,
            format!("cut-closure faces are not conforming before contact edits: {error}"),
        )
    })?;
    let block_indices = blocks
        .iter()
        .enumerate()
        .map(|(index, block)| (block.id.clone(), index))
        .collect::<BTreeMap<_, _>>();
    let mut assigned = BTreeMap::<(usize, [usize; 3]), [BigRational; 3]>::new();
    for (seed_block, row) in replacement_rows {
        let seed = blocks.get(*seed_block).ok_or_else(|| {
            refusal(
                RefusalCode::CertificateNegative,
                "contact row refers to a missing cut-closure child",
            )
        })?;
        let mut points = Vec::with_capacity(row.indices.len());
        for (&index, &target) in row.indices.iter().zip(&row.target_controls) {
            let actual = seed.controls.get(control_index(index)).ok_or_else(|| {
                refusal(
                    RefusalCode::CertificateNegative,
                    "contact-row index is outside the cut-closure child net",
                )
            })?;
            points.push((index, rational_point(*actual)?, rational_point(target)?));
        }
        for (index, source, target) in points {
            propagate_contact_point(
                blocks,
                &block_indices,
                &incidence.interfaces,
                *seed_block,
                index,
                source,
                target,
                &mut assigned,
            )?;
        }
    }
    Ok(())
}

fn propagate_contact_point(
    blocks: &mut [BracketBlock],
    block_indices: &BTreeMap<String, usize>,
    interfaces: &[Interface],
    seed_block: usize,
    seed_index: [usize; 3],
    source: [BigRational; 3],
    target: [BigRational; 3],
    assigned: &mut BTreeMap<(usize, [usize; 3]), [BigRational; 3]>,
) -> Result<(), RequestFailure> {
    let mut queue = VecDeque::from([(seed_block, seed_index)]);
    let mut visited = BTreeSet::<(usize, [usize; 3])>::new();
    while let Some((block_index, index)) = queue.pop_front() {
        if !visited.insert((block_index, index)) {
            continue;
        }
        if blocks[block_index].degrees != [1, 1, 1] || blocks[block_index].controls.len() != 8 {
            return Err(refusal(
                RefusalCode::UnsupportedEdgeClass,
                "contact-row propagation currently requires trilinear cut children",
            ));
        }
        let key = (block_index, index);
        if let Some(previous) = assigned.get(&key) {
            if previous != &target {
                return Err(refusal(
                    RefusalCode::CertificateNegative,
                    "exact interface paths assign conflicting contact targets",
                ));
            }
        } else {
            let control = &mut blocks[block_index].controls[control_index(index)];
            if rational_point(*control)? != source {
                return Err(refusal(
                    RefusalCode::CertificateNegative,
                    "an adjacent cut child does not carry the source contact point",
                ));
            }
            let weight = BigInt::from(control[3]);
            for axis in 0..3 {
                let coordinate = &target[axis] * BigRational::from_integer(weight.clone());
                if coordinate.denom() != &BigInt::one() {
                    return Err(refusal(
                        RefusalCode::ArithmeticOverflow,
                        "contact target is not integral in the shared homogeneous gauge",
                    ));
                }
                control[axis] = coordinate.numer().to_i64().ok_or_else(|| {
                    refusal(
                        RefusalCode::ArithmeticOverflow,
                        "contact-row coordinate exceeded the stored coefficient range",
                    )
                })?;
            }
            assigned.insert(key, target.clone());
        }
        for interface in interfaces {
            let (source_side, destination_side, source_is_first) =
                if interface.first.block == blocks[block_index].id {
                    (&interface.first, &interface.second, true)
                } else if interface.second.block == blocks[block_index].id {
                    (&interface.second, &interface.first, false)
                } else {
                    continue;
                };
            if index[source_side.axis] != usize::from(source_side.upper) {
                continue;
            }
            let destination_index =
                *block_indices.get(&destination_side.block).ok_or_else(|| {
                    refusal(
                        RefusalCode::CertificateNegative,
                        "an exact interface references a missing cut child",
                    )
                })?;
            let mapped = map_control_index(
                index,
                source_side,
                destination_side,
                interface,
                source_is_first,
            )?;
            queue.push_back((destination_index, mapped));
        }
    }
    Ok(())
}

fn map_control_index(
    index: [usize; 3],
    source: &BlockSide,
    destination: &BlockSide,
    interface: &Interface,
    source_is_first: bool,
) -> Result<[usize; 3], RequestFailure> {
    let source_axes = (0..3)
        .filter(|axis| *axis != source.axis)
        .collect::<Vec<_>>();
    let destination_axes = (0..3)
        .filter(|axis| *axis != destination.axis)
        .collect::<Vec<_>>();
    let i = index[source_axes[0]];
    let j = index[source_axes[1]];
    let orientation = interface.orientation;
    let (a, b) = match (source_is_first, orientation.swap) {
        (true, false) => (
            if orientation.flip_first { 1 - i } else { i },
            if orientation.flip_second { 1 - j } else { j },
        ),
        (false, false) => (
            if orientation.flip_first { 1 - i } else { i },
            if orientation.flip_second { 1 - j } else { j },
        ),
        (true, true) => (
            if orientation.flip_second { 1 - j } else { j },
            if orientation.flip_first { 1 - i } else { i },
        ),
        (false, true) => (
            if orientation.flip_first { 1 - j } else { j },
            if orientation.flip_second { 1 - i } else { i },
        ),
    };
    let mut mapped = [0; 3];
    mapped[destination.axis] = usize::from(destination.upper);
    mapped[destination_axes[0]] = a;
    mapped[destination_axes[1]] = b;
    Ok(mapped)
}

fn control_index(index: [usize; 3]) -> usize {
    (index[0] * 2 + index[1]) * 2 + index[2]
}

fn rational_point(control: [i64; 4]) -> Result<[BigRational; 3], RequestFailure> {
    if control[3] <= 0 {
        return Err(refusal(
            RefusalCode::CertificateNegative,
            "a homogeneous control has a nonpositive weight",
        ));
    }
    Ok(std::array::from_fn(|axis| {
        BigRational::new(BigInt::from(control[axis]), BigInt::from(control[3]))
    }))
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
        E::UnsupportedAffineBlock => refusal(
            RefusalCode::UnsupportedEdgeClass,
            "the selected source block is outside the degree-(1,1,1), unit-weight cap-edge constructor",
        ),
        E::UnsupportedSpan => refusal(
            RefusalCode::UnsupportedEdgeClass,
            "the selected block-edge span has unsupported axes or a varying local frame",
        ),
        E::NonOrthogonalFrame => refusal(
            RefusalCode::UnsupportedEdgeClass,
            "the selected cap and wall directions are not perpendicular",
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
