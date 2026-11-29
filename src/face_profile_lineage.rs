//! Builder-authored source lineage for rational profile boundaries.

use crate::{
    bracket::BracketBlock,
    incidence::BlockSide,
    json::{object, Json},
    sketch_arrangement::{LineageKey, LineageRole},
};
use std::collections::BTreeMap;

pub(crate) fn validate_identity(id: &str) -> Result<(), &'static str> {
    if id.trim().is_empty() || id.len() > 128 {
        return Err("face_profile_invalid_lineage_identity");
    }
    Ok(())
}

pub(crate) fn for_sides(
    sides: &[BlockSide],
    blocks: &[BracketBlock],
    sources: &[(Option<String>, bool)],
    operation_id: &str,
) -> Result<BTreeMap<BlockSide, LineageKey>, &'static str> {
    if sources.len() != blocks.len() {
        return Err("face_profile_source_block_count_mismatch");
    }
    let index = blocks
        .iter()
        .enumerate()
        .map(|(i, b)| (b.id.as_str(), i))
        .collect::<BTreeMap<_, _>>();
    let mut lineage = BTreeMap::new();
    for side in sides {
        let i = *index
            .get(side.block.as_str())
            .ok_or("face_profile_lineage_block_missing")?;
        let (entity, source_upper) = &sources[i];
        let (role, sketch_entity_id) = if side.axis == 2 {
            (
                if side.upper {
                    LineageRole::CapEnd
                } else {
                    LineageRole::CapStart
                },
                None,
            )
        } else if side.axis == 1 && side.upper == *source_upper {
            (
                LineageRole::Lateral,
                Some(entity.clone().ok_or("LineageUnavailable")?),
            )
        } else {
            return Err("LineageUnavailable");
        };
        lineage.insert(
            side.clone(),
            LineageKey {
                operation_id: operation_id.into(),
                role,
                sketch_entity_id,
            },
        );
    }
    Ok(lineage)
}

pub(crate) fn attach(
    model: &mut Json,
    lineage: &BTreeMap<BlockSide, LineageKey>,
) -> Result<(), &'static str> {
    let Json::Object(fields) = model else {
        return Err("face_profile_model_invalid");
    };
    let Json::Array(faces) = fields
        .get_mut("design_faces")
        .ok_or("face_profile_design_faces_missing")?
    else {
        return Err("face_profile_design_faces_invalid");
    };
    if faces.len() != lineage.len() {
        return Err("face_profile_lineage_exterior_count_mismatch");
    }
    for face in faces {
        let Json::Object(face_fields) = face else {
            return Err("face_profile_design_face_invalid");
        };
        let block = face_fields
            .get("block")
            .ok_or("face_profile_design_face_block_missing")?
            .text()?
            .to_owned();
        let (axis, upper) = crate::bracket_json::decode_side_name(
            face_fields
                .get("side")
                .ok_or("face_profile_design_face_side_missing")?
                .text()?,
        )
        .map_err(|_| "face_profile_design_face_side_invalid")?;
        let key = lineage
            .get(&BlockSide { block, axis, upper })
            .ok_or("face_profile_lineage_side_missing")?;
        let mut record = object([
            ("operation_id", Json::String(key.operation_id.clone())),
            ("role", Json::String(key.role.as_str().into())),
        ]);
        if let Some(entity) = &key.sketch_entity_id {
            let Json::Object(identity) = &mut record else {
                return Err("face_profile_lineage_record_invalid");
            };
            identity.insert("sketch_entity_id".into(), Json::String(entity.clone()));
        }
        face_fields.insert("lineage".into(), record);
    }
    Ok(())
}
