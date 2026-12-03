//! Resolve all four outer edges against their source lineage before editing a parent.
use super::*;
use crate::{edge_ops::curved_cap, nurbs_body::NurbsBody};

/// Resolve a cap and its requested walls from canonical design identities.
pub(crate) fn scope<'a>(
    stock: &Json,
    target: &'a SelectionTarget,
) -> Result<(&'a str, &'a [String]), RequestFailure> {
    match target {
        SelectionTarget::OuterCapEdges {
            design_face,
            lateral_faces,
        } => Ok((design_face, lateral_faces)),
        SelectionTarget::Edge {
            adjacent_design_faces: pair,
            piece_index: 0,
        } => {
            let rows = stock
                .field("design_faces")
                .and_then(Json::items)
                .map_err(|e| failure(RefusalCode::LineageUnavailable, e))?;
            for row in rows {
                let origin =
                    source(row).map_err(|e| failure(RefusalCode::LineageUnavailable, e))?;
                if matches!(origin.role.as_str(), "cap_end" | "cap_start") {
                    if let Some(i) = pair.iter().position(|name| *name == origin.name) {
                        return Ok((&pair[i], std::slice::from_ref(&pair[1 - i])));
                    }
                }
            }
            Err(failure(
                RefusalCode::UnsupportedEdgeClass,
                "selected edge has no stock cap",
            ))
        }
        _ => Err(failure(
            RefusalCode::UnsupportedEdgeClass,
            "select a complete planar cap perimeter or a single edge at its opposite cap",
        )),
    }
}

pub(crate) fn construct(
    request: &EdgeTreatmentRequest,
) -> Result<(NurbsBody, ConstructionReport), RequestFailure> {
    construct_on(request, None)
}

pub(crate) fn construct_on(
    request: &EdgeTreatmentRequest,
    current: Option<&NurbsBody>,
) -> Result<(NurbsBody, ConstructionReport), RequestFailure> {
    if request.regularity != RegularityMode::Geometric {
        return Err(failure(
            RefusalCode::AnalysisModeUnavailable,
            "cap perimeter analysis qualification is deferred",
        ));
    }
    let (design_face, lateral_faces) = scope(&request.operand, &request.selection.target)?;
    if lateral_faces.len() == 1 && current.is_none() {
        return Err(failure(
            RefusalCode::UnsupportedEdgeClass,
            "single cap edge requires a preceding opposite perimeter",
        ));
    }
    let audit = crate::complex_audit::audit_native_model(&request.operand)
        .map_err(|e| failure(RefusalCode::OperandNotNative, e))?;
    let chains = select_inventory(request, || classify_audited_model(&request.operand))?;
    let reject = |msg| failure(RefusalCode::HostIdentificationFailed, msg);
    let rows = curved_cap::source_rows(&request.operand)?;
    let op_id = if let Some(body) = current {
        let used = body
            .boundary_regions
            .iter()
            .filter_map(|r| {
                r.lineage
                    .field("operation_id")
                    .ok()?
                    .text()
                    .ok()
                    .map(str::to_owned)
            })
            .collect();
        crate::edge_ops::local_edge_span::apply::next_operation_id(&used)?
    } else {
        curved_cap::operation_id(&request.operand, &rows)?
    };
    let mut caps = rows.iter().filter_map(|(side, row)| {
        let origin = source(row).ok()?;
        (origin.name == design_face && matches!(origin.role.as_str(), "cap_end" | "cap_start"))
            .then_some(side)
    });
    let cap = caps
        .next()
        .ok_or_else(|| reject("missing selected extrusion cap"))?;
    if caps.next().is_some() || chains.len() != lateral_faces.len() {
        return Err(failure(
            RefusalCode::UnsupportedEdgeClass,
            "selected creases require one unambiguous cap support",
        ));
    }
    let mut wall_chains = BTreeMap::new();
    for (side, row) in &rows {
        if side.block != cap.block || side.axis == cap.axis {
            continue;
        }
        let wall = source(row).map_err(|e| failure(RefusalCode::LineageUnavailable, e))?;
        if wall.role != "lateral" {
            return Err(reject(
                "selected walls differ from the actual cap perimeter",
            ));
        }
        if !lateral_faces.contains(&wall.name) {
            continue;
        }
        let chain = chains
            .iter()
            .find(|c| {
                c.class == EdgeClass::C
                    && c.piece_index == 0
                    && c.adjacent_design_faces.contains(&wall.name)
            })
            .ok_or_else(|| reject("missing design crease for cap and wall"))?;
        let chain_id = format!(
            "{}|{}|piece:{}",
            chain.adjacent_design_faces[0], chain.adjacent_design_faces[1], chain.piece_index
        );
        wall_chains.insert((side.axis, side.upper), chain_id);
    }
    if wall_chains.len() != lateral_faces.len() {
        return Err(reject("all selected wall regions must be exterior"));
    }
    let q = |v: RationalMeasure| Q::new(v.numerator.into(), v.denominator.into());
    let (size, round) = match request.operation {
        EdgeOperation::Fillet { radius_mm } => (q(radius_mm), true),
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } if q(a) == q(b) => (q(a), false),
        _ => {
            return Err(failure(
                RefusalCode::UnsupportedEdgeClass,
                "complete perimeter requires equal wall and cap setbacks",
            ))
        }
    };
    let source = NurbsBody::from_audited_legacy(&request.operand, &audit)
        .map_err(|e| failure(RefusalCode::OperandNotNative, e))?;
    let (body, widths) = crate::edge_ops::parent_cap_perimeter::construct_on(
        &source,
        current,
        cap,
        &size,
        round,
        &op_id,
        &wall_chains,
    )?;
    let reports = wall_chains
        .into_iter()
        .map(|((axis, _), chain_id)| {
            super::rectangular_perimeter::chain_report(
                &chain_id,
                vec![cap.block.clone()],
                &widths[3 - cap.axis - axis],
                &size,
                lateral_faces.len() == 4,
                round.then_some((cap.block.as_str(), cap)),
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok((body, ConstructionReport { chains: reports }))
}
