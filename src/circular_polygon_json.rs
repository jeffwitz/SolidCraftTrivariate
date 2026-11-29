//! Exchange format for extruded polygons with exact circular through holes.
use crate::{
    bracket_json::{decode_blocks, design, encode, topology},
    circular_polygon::{
        build_circular_polygon_prism, build_circular_polygon_prism_with_sources,
        CircularPolygonBore, CircularPolygonPrism,
    },
    circular_polygon_audit::audit_circular_polygon_prism,
    json::{object, Json},
    polygon_json::{pair, profile},
};

pub(crate) const FAMILY: &str = "polygon_circular_bores_v1";
pub(crate) const LINEAGE_FAMILY: &str = "polygon_circular_bores_v2";
pub(crate) const METHOD: &str = "certified_polygon_circular_bores";
const PARAMETERS: [&str; 4] = ["outer", "bores", "height_mm", "top_shift_mm"];

pub(super) fn bore_values(v: &Json) -> Result<CircularPolygonBore, &'static str> {
    Ok(CircularPolygonBore {
        id: v.field("id")?.text()?.to_owned(),
        center_mm: pair(v.field("center_mm")?)?,
        radius_mm: v.field("radius_mm")?.number()?,
        guard_mm: v.field("guard_mm")?.number()?,
    })
}

fn parse(data: &Json) -> Result<CircularPolygonPrism, &'static str> {
    let list = data.field("bores")?.items()?;
    if !(1..=4).contains(&list.len()) {
        return Err("circular_polygon_bore_count");
    }
    let mut bores = Vec::with_capacity(list.len());
    for v in list {
        v.keys(&["id", "center_mm", "radius_mm", "guard_mm"])?;
        bores.push(bore_values(v)?);
    }
    Ok(CircularPolygonPrism {
        outer: profile(data.field("outer")?)?,
        bores,
        height_mm: data.field("height_mm")?.number()?,
        top_shift_mm: pair(data.field("top_shift_mm")?)?,
    })
}

pub(crate) fn build(recipe: &Json) -> Result<Json, &'static str> {
    recipe.keys(&[&["family"][..], &PARAMETERS].concat())?;
    let r = parse(recipe)?;
    let blocks = build_circular_polygon_prism(&r)?;
    let certified = audit_circular_polygon_prism(&r, &blocks)?;
    let mut model = encode(FAMILY, blocks, &certified.certificate);
    if let Json::Object(fields) = &mut model {
        for key in PARAMETERS {
            fields.insert(key.into(), recipe.field(key)?.clone());
        }
    }
    Ok(model)
}

#[derive(Clone)]
struct BoreIdentity {
    operation_id: String,
    entity_id: String,
}

fn valid_identity(value: &str) -> bool {
    !value.trim().is_empty() && value.len() <= 128
}

fn parse_v2(
    data: &Json,
) -> Result<
    (
        CircularPolygonPrism,
        String,
        Vec<String>,
        std::collections::BTreeMap<String, BoreIdentity>,
    ),
    &'static str,
> {
    data.keys(&[
        "family",
        "base_operation_id",
        "outer",
        "bores",
        "height_mm",
        "top_shift_mm",
    ])?;
    if data.field("family")?.text()? != LINEAGE_FAMILY {
        return Err("circular_polygon_wrong_lineage_family");
    }
    let base_operation_id = data.field("base_operation_id")?.text()?.to_owned();
    if !valid_identity(&base_operation_id) {
        return Err("circular_polygon_invalid_operation_id");
    }
    let outer_json = data.field("outer")?;
    outer_json.keys(&["id", "vertices", "entity_ids"])?;
    let outer = profile(&crate::json::object([
        ("id", outer_json.field("id")?.clone()),
        ("vertices", outer_json.field("vertices")?.clone()),
    ]))?;
    let entity_ids = outer_json
        .field("entity_ids")?
        .items()?
        .iter()
        .map(Json::text)
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .map(str::to_owned)
        .collect::<Vec<_>>();
    if entity_ids.len() != outer.vertices.len() || entity_ids.iter().any(|id| !valid_identity(id)) {
        return Err("circular_polygon_outer_entity_count_or_id");
    }
    let mut ids = std::collections::BTreeSet::new();
    for id in &entity_ids {
        if !ids.insert(id.clone()) {
            return Err("circular_polygon_duplicate_entity_id");
        }
    }
    let mut operation_ids = std::collections::BTreeSet::from([base_operation_id.clone()]);
    let mut bores = Vec::new();
    let mut bore_identities = std::collections::BTreeMap::new();
    let bore_list = data.field("bores")?.items()?;
    if !(1..=4).contains(&bore_list.len()) {
        return Err("circular_polygon_bore_count");
    }
    for item in bore_list {
        item.keys(&[
            "id",
            "operation_id",
            "entity_id",
            "center_mm",
            "radius_mm",
            "guard_mm",
        ])?;
        let bore = bore_values(item)?;
        let operation_id = item.field("operation_id")?.text()?.to_owned();
        let entity_id = item.field("entity_id")?.text()?.to_owned();
        if !valid_identity(&operation_id) || !valid_identity(&entity_id) {
            return Err("circular_polygon_invalid_bore_lineage_id");
        }
        if !operation_ids.insert(operation_id.clone()) {
            return Err("circular_polygon_duplicate_operation_id");
        }
        if !ids.insert(entity_id.clone()) {
            return Err("circular_polygon_duplicate_entity_id");
        }
        if bore_identities
            .insert(
                bore.id.clone(),
                BoreIdentity {
                    operation_id,
                    entity_id,
                },
            )
            .is_some()
        {
            return Err("circular_polygon_duplicate_bore_identity");
        }
        bores.push(bore);
    }
    Ok((
        CircularPolygonPrism {
            outer,
            bores,
            height_mm: data.field("height_mm")?.number()?,
            top_shift_mm: pair(data.field("top_shift_mm")?)?,
        },
        base_operation_id,
        entity_ids,
        bore_identities,
    ))
}

fn lineage_for_v2(
    base_operation_id: &str,
    bore_ids: &std::collections::BTreeMap<String, BoreIdentity>,
    cert: &crate::circular_polygon_audit::CircularPolygonCertificate,
    sources: &[(
        crate::incidence::BlockSide,
        crate::circular_polygon::CircularPolygonFaceSource,
    )],
) -> Result<
    Vec<(
        crate::incidence::BlockSide,
        crate::sketch_arrangement::LineageKey,
    )>,
    &'static str,
> {
    use crate::sketch_arrangement::{LineageKey, LineageRole};
    let source_by_side = sources
        .iter()
        .cloned()
        .collect::<std::collections::BTreeMap<_, _>>();
    let mut result = Vec::with_capacity(cert.certificate.design_faces.len());
    for (side, _) in &cert.certificate.design_faces {
        let key = match source_by_side.get(side) {
            Some(crate::circular_polygon::CircularPolygonFaceSource::Outer(entity_id)) => {
                LineageKey {
                    operation_id: base_operation_id.to_owned(),
                    role: LineageRole::Lateral,
                    sketch_entity_id: Some(entity_id.clone()),
                }
            }
            Some(crate::circular_polygon::CircularPolygonFaceSource::Bore(bore_id)) => {
                let bore = bore_ids
                    .get(bore_id)
                    .ok_or("circular_polygon_bore_lineage_missing")?;
                LineageKey {
                    operation_id: bore.operation_id.clone(),
                    role: LineageRole::BoreWall,
                    sketch_entity_id: Some(bore.entity_id.clone()),
                }
            }
            None if side.axis == 2 => LineageKey {
                operation_id: base_operation_id.to_owned(),
                role: if side.upper {
                    LineageRole::CapEnd
                } else {
                    LineageRole::CapStart
                },
                sketch_entity_id: None,
            },
            None => return Err("circular_polygon_exterior_source_missing"),
        };
        result.push((side.clone(), key));
    }
    Ok(result)
}

pub(crate) fn build_v2(recipe: &Json) -> Result<Json, &'static str> {
    let (r, base_operation_id, outer_entity_ids, bore_ids) = parse_v2(recipe)?;
    let (blocks, sources) = build_circular_polygon_prism_with_sources(&r, Some(&outer_entity_ids))?;
    let certified = audit_circular_polygon_prism(&r, &blocks)?;
    let lineage = lineage_for_v2(&base_operation_id, &bore_ids, &certified, &sources)?;
    let mut model = crate::bracket_json::encode_with_lineage(
        LINEAGE_FAMILY,
        blocks,
        &certified.certificate,
        &lineage,
    )?;
    if let Json::Object(fields) = &mut model {
        for key in [
            "base_operation_id",
            "outer",
            "bores",
            "height_mm",
            "top_shift_mm",
        ] {
            fields.insert(key.into(), recipe.field(key)?.clone());
        }
    }
    Ok(model)
}

pub(crate) fn audit(data: &Json) -> Result<Json, &'static str> {
    if data.field("schema")?.text()? == LINEAGE_FAMILY {
        return audit_v2(data);
    }
    data.keys(
        &[
            &["schema", "blocks", "topology", "design_faces"][..],
            &PARAMETERS,
        ]
        .concat(),
    )?;
    let r = parse(data)?;
    let blocks = decode_blocks(data)?;
    let cert = audit_circular_polygon_prism(&r, &blocks)?;
    let c = &cert.certificate;
    if data.field("topology")? != &topology(&c.incidence)
        || data.field("design_faces")? != &design(c)
    {
        return Err("circular_polygon_topology_or_provenance_mismatch");
    }
    let n = |v: i64| Json::Number(v.to_string());
    Ok(object([
        ("status", Json::String("valid".into())),
        ("method", Json::String(METHOD.into())),
        ("blocks", n(blocks.len() as i64)),
        ("shared_faces", n(c.incidence.interfaces.len() as i64)),
        ("exterior_sides", n(c.incidence.exterior.len() as i64)),
        ("through_bores", n(r.bores.len() as i64)),
        (
            "determinant_lower_bound_mm3",
            Json::Number(c.determinant_lower_bound_mm3.to_string()),
        ),
        ("hausdorff_error_upper_bound_mm", n(0)),
        (
            "projected_area_exact",
            object([
                ("outer_area_twice_mm2", n(cert.outer_area_twice_mm2)),
                ("pi_coefficient_mm2", n(-cert.sum_squared_radii_mm2)),
            ]),
        ),
        ("extrusion_height_mm", n(r.height_mm.into())),
    ]))
}

fn audit_v2(data: &Json) -> Result<Json, &'static str> {
    data.keys(&[
        "schema",
        "blocks",
        "topology",
        "design_faces",
        "base_operation_id",
        "outer",
        "bores",
        "height_mm",
        "top_shift_mm",
    ])?;
    let recipe = crate::json::object([
        ("family", Json::String(LINEAGE_FAMILY.into())),
        (
            "base_operation_id",
            data.field("base_operation_id")?.clone(),
        ),
        ("outer", data.field("outer")?.clone()),
        ("bores", data.field("bores")?.clone()),
        ("height_mm", data.field("height_mm")?.clone()),
        ("top_shift_mm", data.field("top_shift_mm")?.clone()),
    ]);
    let rebuilt = build_v2(&recipe)?;
    if rebuilt != *data {
        return Err("circular_polygon_lineage_reconstruction_mismatch");
    }
    let blocks = decode_blocks(data)?;
    let (r, _, _, _) = parse_v2(&recipe)?;
    let cert = audit_circular_polygon_prism(&r, &blocks)?;
    let c = &cert.certificate;
    let n = |v: i64| Json::Number(v.to_string());
    Ok(object([
        ("status", Json::String("valid".into())),
        ("method", Json::String(METHOD.into())),
        ("blocks", n(blocks.len() as i64)),
        ("shared_faces", n(c.incidence.interfaces.len() as i64)),
        ("exterior_sides", n(c.incidence.exterior.len() as i64)),
        ("through_bores", n(r.bores.len() as i64)),
        (
            "determinant_lower_bound_mm3",
            Json::Number(c.determinant_lower_bound_mm3.to_string()),
        ),
        ("hausdorff_error_upper_bound_mm", n(0)),
        (
            "projected_area_exact",
            object([
                ("outer_area_twice_mm2", n(cert.outer_area_twice_mm2)),
                ("pi_coefficient_mm2", n(-cert.sum_squared_radii_mm2)),
            ]),
        ),
        ("extrusion_height_mm", n(r.height_mm.into())),
    ]))
}
