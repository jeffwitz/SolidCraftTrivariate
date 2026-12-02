use super::*;
use crate::{
    constraint_system::Ratio,
    json::object,
    nurbs_body::{DesignBoundaryRegion, EmbeddedDesignEdge, FoldSegment},
    nurbs_interface::BoundaryRegion,
};

fn name(face: &DesignBoundaryRegion) -> Result<String> {
    let read = || -> std::result::Result<String, &'static str> {
        let lineage = &face.lineage;
        let entity = match lineage.field("sketch_entity_id") {
            Ok(Json::Null) | Err(_) => None,
            Ok(value) => Some(value.text()?),
        };
        Ok(crate::edge_ops::request::design_face_name(
            lineage.field("operation_id")?.text()?,
            lineage.field("role")?.text()?,
            entity,
        ))
    };
    read().map_err(|e| error(RefusalCode::LineageUnavailable, e))
}

fn canonical(fold: &FoldSegment) -> Result<()> {
    if fold.crease_axis != 0
        || fold.outer_axis != 1
        || !fold.outer_upper
        || fold.axial_axis != 2
        || fold.crease != Ratio::one()
    {
        return Err(error(
            RefusalCode::UnsupportedEdgeClass,
            "embedded edit requires the canonical folded-parent orientation",
        ));
    }
    Ok(())
}

pub(super) fn oriented_operation(
    body: &NurbsBody,
    edge: &EmbeddedDesignEdge,
    fold: &FoldSegment,
    request: &EdgeTreatmentRequest,
) -> Result<EdgeOperation> {
    canonical(fold)?;
    let mut left = None;
    let mut right = None;
    for face in body
        .boundary_regions
        .iter()
        .filter(|f| f.region.parent_id == fold.parent_id && f.region.axis == 1 && f.region.upper)
    {
        if face.metadata.field("source_domain").is_ok() {
            return Err(error(
                RefusalCode::LineageUnavailable,
                "nonaffine source-curve parameter transport on edited rails is not qualified",
            ));
        }
        let slot = if face.region.domain[0][1].cmp_value(&fold.crease).is_le() {
            &mut left
        } else if face.region.domain[0][0].cmp_value(&fold.crease).is_ge() {
            &mut right
        } else {
            return Err(error(
                RefusalCode::LineageUnavailable,
                "source semantic boundary crosses the declared crease",
            ));
        };
        let actual = name(face)?;
        if slot.as_ref().is_some_and(|v| v != &actual) {
            return Err(error(
                RefusalCode::LineageUnavailable,
                "fold rail has mixed design identities",
            ));
        }
        *slot = Some(actual);
    }
    let (Some(left), Some(right)) = (left, right) else {
        return Err(error(
            RefusalCode::LineageUnavailable,
            "missing design side of prepared crease",
        ));
    };
    if key(&[left.clone(), right.clone()], edge.piece_index)
        != key(&edge.adjacent_design_faces, edge.piece_index)
    {
        return Err(error(
            RefusalCode::LineageUnavailable,
            "fold does not carry its declared design-face pair",
        ));
    }
    let SelectionTarget::Edge {
        adjacent_design_faces,
        ..
    } = &request.selection.target
    else {
        unreachable!()
    };
    Ok(match request.operation {
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } if adjacent_design_faces[0] != left => EdgeOperation::Chamfer {
            setback_first_mm: b,
            setback_second_mm: a,
        },
        operation => operation,
    })
}

pub(super) fn replace_regions(
    candidate: &mut NurbsBody,
    baseline: &NurbsBody,
    edge: &EmbeddedDesignEdge,
    edits: &[EditedFold],
    operation_index: usize,
) -> Result<()> {
    for (fold, edit) in edge.segments.iter().zip(edits) {
        candidate.boundary_regions.retain(|f| {
            !(f.region.parent_id == fold.parent_id && f.region.axis == 1 && f.region.upper)
        });
        for face in baseline.boundary_regions.iter().filter(|f| {
            f.region.parent_id == fold.parent_id && f.region.axis == 1 && f.region.upper
        }) {
            let mut face = face.clone();
            if face.region.domain[0][1] == Ratio::one() {
                face.region.domain[0][1] = edit.contact_knots[0];
            } else if face.region.domain[0][0] == Ratio::one() {
                face.region.domain[0][0] = edit.contact_knots[1];
            } else {
                return Err(error(
                    RefusalCode::LineageUnavailable,
                    "source folded side lacks its complete crease interval",
                ));
            }
            candidate.boundary_regions.push(face);
        }
        let domain = edit
            .parent
            .domain()
            .map_err(|e| error(RefusalCode::OperandNotNative, format!("{e:?}")))?;
        let operation = format!("native-edge-treatment-{operation_index}");
        candidate.boundary_regions.push(DesignBoundaryRegion {
            region: BoundaryRegion {
                parent_id: fold.parent_id.clone(),
                axis: 1,
                upper: true,
                domain: [edit.contact_knots, domain[2]],
            },
            feature: format!("{operation}/profile"),
            lineage: object([
                ("operation_id", Json::String(operation)),
                ("role", Json::String("treatment".into())),
                ("sketch_entity_id", Json::Null),
            ]),
            metadata: object([]),
        });
    }
    Ok(())
}
