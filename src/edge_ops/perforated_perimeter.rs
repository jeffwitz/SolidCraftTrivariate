//! An outer rim and a through-cut commute if the complete cut profile stays
//! strictly inside every treated section. Replay both constructions to prove it.
use super::*;

pub(super) fn from_history(
    request: &EdgeTreatmentRequest,
    root: &Json,
    operations: &[Json],
) -> Result<(Json, ConstructionReport), RequestFailure> {
    let (cut, earlier) = operations
        .split_last()
        .filter(|(event, _)| {
            event.field("engine").and_then(Json::text) == Ok("face_profile_extrusion_v1")
        })
        .ok_or_else(|| {
            failure(
                RefusalCode::UnsupportedEdgeClass,
                "outer edges require a preceding native through-cut of rectangular stock",
            )
        })?;
    let stock = crate::edge_treatment_complex::replay_independent_operations(root, earlier)
        .map_err(|e| failure(RefusalCode::OperandNotNative, e))?;
    construct(request, &stock, cut)
}

pub(crate) fn construct(
    request: &EdgeTreatmentRequest,
    stock: &Json,
    cut: &Json,
) -> Result<(Json, ConstructionReport), RequestFailure> {
    let SelectionTarget::OuterCapEdges {
        design_face,
        lateral_faces,
    } = &request.selection.target
    else {
        return Err(failure(
            RefusalCode::HostIdentificationFailed,
            "expected explicit outer cap edges",
        ));
    };
    let walls = lateral_faces.iter().collect::<BTreeSet<_>>();
    let mut on_stock = request.clone();
    on_stock.operand = stock.clone();
    on_stock.selection.target = SelectionTarget::Face {
        design_face: design_face.clone(),
    };
    let selected = classify_request(&on_stock)?;
    // The strictly interior cut preserves the four complete outer creases.
    let actual_walls = selected
        .iter()
        .flat_map(|chain| &chain.adjacent_design_faces)
        .filter(|f| *f != design_face)
        .collect::<BTreeSet<_>>();
    if walls != actual_walls
        || walls.len() != 4
        || selected.len() != 4
        || !selected
            .iter()
            .all(|c| c.class == EdgeClass::C && c.piece_index == 0)
    {
        return Err(failure(
            RefusalCode::HostIdentificationFailed,
            "selection does not match all four outer edges of the original cap",
        ));
    }
    let (rim, mut report) = construct_treat_edges_geometry(&on_stock)?;
    let result = crate::face_profile_extrusion::replay_cut(&rim, cut).map_err(|e| {
        failure(
            match e {
                "profile_cut_interacts_with_treated_rim" => RefusalCode::InteractionWithFeature,
                "profile_cut_planar_jacobian_indeterminate" => {
                    RefusalCode::CertificateIndeterminate
                }
                _ => RefusalCode::SectionPlannerRefused,
            },
            e,
        )
    })?;
    let project = |e| failure(RefusalCode::LineageUnavailable, e);
    let rows = result
        .field("design_faces")
        .and_then(Json::items)
        .map_err(project)?;
    let mut cap_sectors = Vec::new();
    for row in rows {
        if source(row).map_err(project)?.name == *design_face {
            let side = row.field("side").and_then(Json::text).map_err(project)?;
            let equation = match side {
                "w0" => "w=0",
                "w1" => "w=1",
                _ => return Err(project("unexpected perforated cap orientation")),
            };
            cap_sectors.push(SingularSetRecord {
                block_id: row
                    .field("block")
                    .and_then(Json::text)
                    .map_err(project)?
                    .into(),
                parameter_equation: equation.into(),
            });
        }
    }
    if cap_sectors.is_empty() {
        return Err(project("perforated cap lineage is missing"));
    }
    let old = crate::bracket_json::decode_blocks(&request.operand).map_err(project)?;
    let changed = crate::bracket_json::decode_blocks(&result)
        .map_err(project)?
        .into_iter()
        .filter(|b| {
            !old.iter()
                .any(|a| a.id == b.id && a.degrees == b.degrees && a.controls == b.controls)
        })
        .map(|b| b.id)
        .collect::<Vec<_>>();
    for chain in &mut report.chains {
        chain.affected_blocks = changed.clone();
        if !chain.singular_sets.is_empty() {
            chain.singular_sets = cap_sectors.clone();
        }
        chain.certificates.push(CertificateRecord {
            name: "through_cut_outer_rim_separation".into(),
            domain: "each stored cut sector throughout each axial stock layer".into(),
            method: "strictly interior profile controls, certified section maps and complete sector incidence".into(),
            status: CertificateStatus::Valid,
            bound: None,
        });
    }
    Ok((result, report))
}
