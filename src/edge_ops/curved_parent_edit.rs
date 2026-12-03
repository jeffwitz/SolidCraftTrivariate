//! Preserve the parents of a curved opening adjoining a rounded outer wall.
use super::{
    curved_band::{compact_offset_span, unit_direction},
    curved_cap,
    curved_collar_assembly::VolumeChart,
    curved_collar_parent::{contact_frame, treatment_parent_spans},
    curved_volume::{measure, removed_volume_interval, report_interval},
    local_edge_span::{
        apply::{existing_treatment_ids, next_operation_id, refusal, treatment_face_row},
        selection::ResolvedDesignChain,
    },
    request::{resolve_selected_spans, ClassifiedChain, RequestFailure},
    *,
};
use crate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    exact::{bezier::Q, vector::dot3_q},
    incidence::BlockSide,
    nurbs_body::NurbsBody,
};
use num_traits::Zero;
use std::collections::BTreeSet;

type Result<T> = std::result::Result<T, RequestFailure>;
fn inconclusive(s: impl Into<String>) -> RequestFailure {
    refusal(RefusalCode::CertificateIndeterminate, s)
}

pub(crate) fn try_construct(
    request: &EdgeTreatmentRequest,
) -> Option<Result<(NurbsBody, ConstructionReport)>> {
    // The audited legacy topology declares its collapsed faces. Those bodies
    // retain their native singular-volume constructor for subsequent rim edits.
    if request
        .operand
        .field("topology")
        .and_then(|t| t.field("collapsed_faces"))
        .and_then(Json::items)
        .is_ok_and(|faces| !faces.is_empty())
    {
        return None;
    }
    try_construct_on(request, None, None)
}

/// Resolve the rim on its sharp reference. A previously replayed edit may
/// coexist on a disjoint layer. Shared edited parents require a separate
/// construction and are refused before changing their controls or lineage.
pub(crate) fn try_construct_on(
    request: &EdgeTreatmentRequest,
    current: Option<&NurbsBody>,
    reference: Option<&crate::embedded_edge_edit::ParentEdgeReference>,
) -> Option<Result<(NurbsBody, ConstructionReport)>> {
    let SelectionTarget::Edge {
        adjacent_design_faces,
        ..
    } = &request.selection.target
    else {
        return None;
    };
    if !adjacent_design_faces.iter().any(|name| {
        crate::json::parse(name)
            .ok()
            .and_then(|j| j.items().ok()?.get(1)?.text().ok().map(str::to_owned))
            .as_deref()
            == Some("through_wall")
    }) {
        return None;
    }
    let chains = match reference {
        Some(reference) => {
            super::request::select_inventory(request, || Ok(reference.chains.clone()))
        }
        None => classify_request(request),
    }
    .ok()?;
    let [chain] = chains.as_slice() else {
        return None;
    };
    if chain.class != EdgeClass::C {
        return None;
    }
    let resolved = resolve_selected_spans(&request.operand, &chains).ok()?;
    let [ring] = resolved.as_slice() else {
        return None;
    };
    if !ring.closed {
        return None;
    }
    let rows = curved_cap::source_rows(&request.operand).ok()?;
    let blocks = crate::bracket_json::decode_blocks(&request.operand).ok()?;
    let ends = |side: &BlockSide| {
        rows.get(side)
            .and_then(|r| r.field("lineage").ok()?.field("role").ok()?.text().ok())
            .is_some_and(|r| matches!(r, "cap_start" | "cap_end"))
    };
    let mut sectors = Vec::new();
    for segment in &ring.segments {
        let [span] = segment.block_spans.as_slice() else {
            return None;
        };
        let [first, second] = &span.fixed_sides;
        let (cap, wall) = match (ends(first), ends(second)) {
            (true, false) => (first, second),
            (false, true) => (second, first),
            _ => return None,
        };
        let block = blocks.iter().find(|b| b.id == span.block)?;
        let opposite = BlockSide {
            upper: !cap.upper,
            ..cap.clone()
        };
        let layered_curve = block.degrees[cap.axis] == 1
            && block.degrees[span.parameter_axis] > 1
            && !rows.contains_key(&opposite);
        if block.degrees[cap.axis] != 2 && !layered_curve {
            return None;
        }
        sectors.push((block, cap, wall));
    }
    Some(construct(
        request,
        chain,
        ring,
        &sectors,
        current,
        reference.map(|r| &r.parents),
    ))
}

type Sector<'a> = (&'a BracketBlock, &'a BlockSide, &'a BlockSide);

fn construct(
    request: &EdgeTreatmentRequest,
    chain: &ClassifiedChain,
    ring: &ResolvedDesignChain,
    sectors: &[Sector],
    current: Option<&NurbsBody>,
    baseline: Option<&NurbsBody>,
) -> Result<(NurbsBody, ConstructionReport)> {
    let (size, fillet, tolerance) = curved_cap::operation_parameters(request)?;
    let fresh;
    let baseline = match baseline {
        Some(b) => b,
        None => {
            fresh = NurbsBody::from_legacy(&request.operand).map_err(inconclusive)?;
            &fresh
        }
    };
    let mut body = if let Some(current) = current {
        for &(local, _, _) in sectors {
            let parent = |body: &NurbsBody| body.parents.iter().position(|p| p.id == local.id);
            let unchanged = parent(current)
                .zip(parent(baseline))
                .is_some_and(|(a, b)| current.parents[a] == baseline.parents[b]);
            if !unchanged {
                return Err(refusal(
                    RefusalCode::InteractionWithFeature,
                    "the selected spline rim shares a parent with an existing edit",
                ));
            }
        }
        current.clone()
    } else {
        baseline.clone()
    };
    let mut affected = BTreeSet::new();
    let mut charts = Vec::new();
    let mut curves = Vec::new();
    let mut singular_sets = Vec::new();
    let mut bound = Q::zero();
    let chain_id = format!(
        "{}|{}|piece:{}",
        chain.adjacent_design_faces[0], chain.adjacent_design_faces[1], chain.piece_index
    );
    let mut used: BTreeSet<_> = existing_treatment_ids(&request.operand)
        .into_iter()
        .collect();
    for region in &body.boundary_regions {
        used.insert(
            region
                .lineage
                .field("operation_id")
                .and_then(Json::text)
                .map_err(inconclusive)?
                .to_owned(),
        );
    }
    let operation = next_operation_id(&used)?;
    let mut plane = None;
    for &(local, cap, wall) in sectors {
        if !affected.insert(local.id.clone()) {
            return Err(inconclusive("closed collar repeats a parent"));
        }
        let parent = body
            .parents
            .iter_mut()
            .find(|p| p.id == local.id)
            .ok_or_else(|| inconclusive("missing source parent"))?;
        let source = BracketBlock {
            id: parent.id.clone(),
            degrees: parent.degrees,
            controls: parent.controls.clone(),
        };
        let (rim, back, inward) = contact_frame(&source, cap, wall).map_err(inconclusive)?;
        let (unit, length) =
            unit_direction(&inward).map_err(|_| inconclusive("invalid collar depth"))?;
        if size > length {
            return Err(refusal(
                RefusalCode::SizeExceedsLocalLimit,
                "setback exceeds the depth of the editable collar layer",
            ));
        }
        let full_height = size == length;
        let start = std::array::from_fn(|a| &rim[0][a] / &rim[0][3]);
        let frame = (unit.clone(), dot3_q(&unit, &start), length);
        if plane.as_ref().is_some_and(|p| p != &frame) {
            return Err(inconclusive("collar layers have different end planes"));
        }
        plane = Some(frame);
        let offsets =
            compact_offset_span(&rim, &back, &inward, &size, &tolerance).map_err(|e| {
                refusal(
                    RefusalCode::OffsetNotCertifiable,
                    format!("curved lip contact: {e:?}"),
                )
            })?;
        let contacts: Vec<_> = offsets
            .iter()
            .map(|s| (s.interval.clone(), &s.offset))
            .collect();
        let candidate = treatment_parent_spans(&source, cap, wall, &contacts, &size, fillet)
            .map_err(inconclusive)?;
        super::parent_orientation::certify(&candidate, None, &mut singular_sets)?;
        let stride = source.degrees[wall.axis + 1..]
            .iter()
            .map(|d| d + 1)
            .product::<usize>();
        let outer_controls: Vec<_> = source
            .controls
            .iter()
            .enumerate()
            .filter(|(i, _)| {
                (i / stride) % (source.degrees[wall.axis] + 1) == usize::from(!wall.upper)
            })
            .map(|(_, h)| h.map(|n| Q::from_integer(n.into())))
            .collect();
        *parent = candidate;
        assign_wall_lineage(&mut body, wall, cap, full_height, &operation, &chain_id)?;
        for offset in offsets {
            if ![&unit, &unit.clone().map(|q| -q)].into_iter().any(|n| {
                super::curved_band::chart_orientation(&offset.offset, &offset.back, n).is_some()
                    && super::curved_band::chart_orientation(&offset.source, &offset.offset, n)
                        .is_some()
            }) {
                return Err(inconclusive(
                    "the cap or its removed strip does not preserve planar orientation",
                ));
            }
            charts.push(VolumeChart {
                source: offset.source.clone(),
                offset: offset.offset.clone(),
                unit_inward: unit.clone(),
            });
            curves.push((offset.source, offset.offset, outer_controls.clone()));
            bound = bound.max(offset.error_bound);
        }
    }
    let (unit, height, depth) = plane.ok_or_else(|| inconclusive("empty curved collar"))?;
    for p in body.parents.iter().filter(|p| !affected.contains(&p.id)) {
        if p.controls.iter().any(|h| {
            dot3_q(
                &unit,
                &std::array::from_fn(|a| Q::new(h[a].into(), h[3].into())),
            ) < &height + &depth
        }) {
            return Err(inconclusive("other material enters the collar slab"));
        }
    }
    body.validate_interface_orientation()
        .map_err(inconclusive)?;
    body.validate_structure().map_err(inconclusive)?;
    super::curved_rim_certificate::certify_closed_rim(&curves, &unit).map_err(inconclusive)?;
    let (change, volume_error) = report_interval(removed_volume_interval(&charts, &size, fillet)?)?;
    let approximate = !bound.is_zero();
    let certificate = CertificateRecord {
        name: if fillet { "closed_curved_fillet" } else { "closed_curved_chamfer" }.into(),
        domain: format!("{} selected sectors", ring.segments.len()),
        method: "certified offset, exact parent interfaces, positive interior orientation and simple closed annular boundary".into(),
        status: CertificateStatus::Valid,
        bound: None,
    };
    Ok((
        body,
        ConstructionReport {
            chains: vec![ChainConstructionReport {
                chain_id,
                class: EdgeClass::C,
                curve_type: CurveType::RationalSpline,
                accuracy: if approximate {
                    ConstructionAccuracy::CertifiedApproximation
                } else {
                    ConstructionAccuracy::Exact
                },
                approximation_bound_mm: Some(measure(&bound)?),
                approximation_method: approximate.then(|| {
                    if fillet {
                        "certified normal contact and exact meridional quarter circle"
                    } else {
                        "certified normal contact and straight meridional section"
                    }
                    .into()
                }),
                regularity: RegularityMode::Geometric,
                singular_sets,
                certificates: vec![certificate],
                affected_blocks: affected.into_iter().collect(),
                knot_closure_size: 0,
                signed_volume_change_mm3: change,
                signed_volume_error_bound_mm3: Some(volume_error),
            }],
        },
    ))
}

pub(super) fn assign_wall_lineage(
    body: &mut NurbsBody,
    wall: &BlockSide,
    cap: &BlockSide,
    full_height: bool,
    op: &str,
    id: &str,
) -> Result<()> {
    let split = if full_height {
        None
    } else {
        Some(Ratio::new(1, 2).map_err(inconclusive)?)
    };
    assign_wall_lineage_at(body, wall, cap, split, op, id)
}
pub(super) fn assign_wall_lineage_at(
    body: &mut NurbsBody,
    wall: &BlockSide,
    cap: &BlockSide,
    split: Option<Ratio>,
    op: &str,
    id: &str,
) -> Result<()> {
    let original = body
        .boundary_regions
        .iter_mut()
        .find(|r| {
            r.region.parent_id == wall.block
                && r.region.axis == wall.axis
                && r.region.upper == wall.upper
        })
        .ok_or_else(|| inconclusive("missing through-wall lineage"))?;
    let mut treatment = original.clone();
    let row = treatment_face_row(wall, op, id)?;
    treatment.feature = row
        .field("feature")
        .and_then(Json::text)
        .map_err(inconclusive)?
        .into();
    treatment.lineage = row.field("lineage").map_err(inconclusive)?.clone();
    treatment.metadata = crate::json::object([]);
    let Some(half) = split else {
        *original = treatment;
        return Ok(());
    };
    let axis = (0..3)
        .filter(|a| *a != wall.axis)
        .position(|a| a == cap.axis)
        .ok_or_else(|| inconclusive("invalid wall axes"))?;
    original.region.domain[axis][usize::from(cap.upper)] = half;
    treatment.region.domain[axis][usize::from(!cap.upper)] = half;
    body.boundary_regions.push(treatment);
    Ok(())
}
