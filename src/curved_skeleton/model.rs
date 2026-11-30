//! Model encoding, lineage transfer and replay audit for curved sections.

use super::cells::{ancestors, internal_loop, is_curved, loops, unscale, CollarSide, SpanKey};
use super::input::FAMILY;
use super::{Section, METHOD};
use crate::bracket_audit::BracketCertificate;
use crate::exact::bezier::Q;
use crate::incidence::{enumerate_faces, BlockSide};
use crate::json::{object, Json};
use crate::sketch_arrangement::{LineageKey, LineageRole};
use num_traits::Zero;
use std::collections::BTreeMap;

fn n(value: impl ToString) -> Json {
    Json::Number(value.to_string())
}

fn rational(v: &Q) -> Json {
    object([("numerator", n(v.numer())), ("denominator", n(v.denom()))])
}

fn loop_ids(section: &Section) -> Vec<String> {
    std::iter::once(section.sketch.outer.recipe_id.clone())
        .chain(
            section
                .sketch
                .operations
                .iter()
                .map(|o| o.contour.recipe_id.clone()),
        )
        .collect()
}

fn rename(tag: &str, ids: &[String]) -> String {
    tag.split('/')
        .map(|part| {
            (0..ids.len())
                .find(|&l| internal_loop(l) == part)
                .map_or(part.to_owned(), |l| ids[l].clone())
        })
        .collect::<Vec<_>>()
        .join("/")
}

fn span_of_entity(internal: &str) -> Result<SpanKey, &'static str> {
    let body = internal.strip_prefix('s').ok_or("LineageUnavailable")?;
    let (l, s) = body.split_once('_').ok_or("LineageUnavailable")?;
    Ok((
        l.parse().map_err(|_| "LineageUnavailable")?,
        s.parse().map_err(|_| "LineageUnavailable")?,
    ))
}

fn key(operation_id: &str, role: LineageRole, entity: Option<&str>) -> LineageKey {
    LineageKey {
        operation_id: operation_id.to_owned(),
        role,
        sketch_entity_id: entity.map(str::to_owned),
    }
}

fn lineage_json(key: &LineageKey) -> Json {
    let mut fields = vec![
        ("operation_id", Json::String(key.operation_id.clone())),
        ("role", Json::String(key.role.as_str().into())),
    ];
    if let Some(entity) = &key.sketch_entity_id {
        fields.push(("sketch_entity_id", Json::String(entity.clone())));
    }
    Json::Object(fields.into_iter().map(|(k, v)| (k.into(), v)).collect())
}

fn source_domain(section: &Section, span: SpanKey, params: &[Q; 2]) -> Option<Json> {
    let span_ref = &loops(&section.sketch)[span.0][span.1];
    let source = span_ref.source.as_ref()?;
    let [t0, t1] = &source.interval;
    let map = |t: &Q| t0 + t * (t1 - t0);
    Some(object([
        ("entity_id", Json::String(span_ref.entity_id.clone())),
        ("source_span_index", n(source.span_index)),
        (
            "oriented_subinterval",
            Json::Array(vec![rational(&map(&params[0])), rational(&map(&params[1]))]),
        ),
    ]))
}

type Face = (String, LineageKey, Option<Json>);

/// Design label and lineage of an exterior collar side.
fn collar_face(section: &Section, side: &CollarSide) -> Result<Face, &'static str> {
    let sketch = &section.sketch;
    let ids = loop_ids(section);
    let base = &sketch.base_operation_id;
    match side {
        CollarSide::Curve { key: span, params } => {
            let entity = &loops(sketch)[span.0][span.1].entity_id;
            let domain = source_domain(section, *span, params);
            if span.0 == 0 {
                Ok((
                    format!("outer/{}", ids[0]),
                    key(base, LineageRole::Lateral, Some(entity)),
                    domain,
                ))
            } else {
                let op = &sketch.operations[span.0 - 1];
                Ok((
                    format!("feature/{}/wall", ids[span.0]),
                    key(&op.operation_id, LineageRole::ThroughWall, Some(entity)),
                    domain,
                ))
            }
        }
        CollarSide::Cap { loop_index, height } => {
            if height.is_zero() {
                return Ok(("start".into(), key(base, LineageRole::CapStart, None), None));
            }
            if height == &sketch.height {
                return Ok(("end".into(), key(base, LineageRole::CapEnd, None), None));
            }
            let i = ancestors(sketch, *loop_index)
                .into_iter()
                .rev()
                .find(|&i| sketch.operations[i].z.contains(height))
                .ok_or("LineageUnavailable")?;
            let op = &sketch.operations[i];
            let lower = height == &op.z[0];
            let role = if op.add {
                if lower {
                    LineageRole::CapStart
                } else {
                    LineageRole::CapEnd
                }
            } else {
                LineageRole::PocketFloor
            };
            let tag = format!(
                "feature/{}/{}",
                ids[i + 1],
                if lower { "lower" } else { "upper" }
            );
            Ok((tag, key(&op.operation_id, role, None), None))
        }
    }
}

/// Design label and lineage of an exterior planner side (exact loops only).
fn planner_face(
    section: &Section,
    tag: &str,
    planned: &LineageKey,
) -> Result<(String, LineageKey), &'static str> {
    let ids = loop_ids(section);
    let mut lineage = planned.clone();
    if let Some(internal) = &planned.sketch_entity_id {
        let (l, s) = span_of_entity(internal)?;
        let spans = loops(&section.sketch)
            .get(l)
            .copied()
            .ok_or("LineageUnavailable")?;
        if is_curved(spans) {
            return Err("curved_skeleton_offset_polygon_exposed");
        }
        lineage.sketch_entity_id =
            Some(spans.get(s).ok_or("LineageUnavailable")?.entity_id.clone());
    }
    Ok((rename(tag, &ids), lineage))
}

fn plan_json(section: &Section, blocks: usize) -> Json {
    let ids = loop_ids(section);
    let loop_rows = loops(&section.sketch)
        .iter()
        .zip(&ids)
        .zip(&section.polygons)
        .map(|((spans, id), polygon)| {
            object([
                ("id", Json::String(id.clone())),
                ("bezier_spans", n(spans.len())),
                ("curved", Json::Bool(is_curved(spans))),
                (
                    "planner_polygon",
                    Json::Array(
                        polygon
                            .iter()
                            .map(|v| Json::Array(vec![n(v[0]), n(v[1])]))
                            .collect(),
                    ),
                ),
            ])
        })
        .collect();
    object([
        ("method", Json::String(METHOD.into())),
        (
            "planner_method",
            Json::String(section.partition.method.into()),
        ),
        ("planner_scale_per_mm", n(&section.scale)),
        ("refinement_rounds", n(section.rounds)),
        ("loops", Json::Array(loop_rows)),
        ("blocks", n(blocks)),
        ("planner_blocks", n(section.partition.blocks.len())),
        ("collar_blocks", n(section.collar.blocks.len())),
        (
            "boundary_certificate",
            Json::String("control_hull_separation_offset_clearance_exact_nesting".into()),
        ),
        (
            "jacobian_certificate",
            Json::String("spatial_bernstein_interval".into()),
        ),
    ])
}

pub(super) fn encode(recipe: &Json, section: &Section) -> Result<Json, &'static str> {
    let mut blocks = section
        .partition
        .blocks
        .iter()
        .map(|b| unscale(b, &section.scale))
        .collect::<Result<Vec<_>, _>>()?;
    blocks.extend(section.collar.blocks.iter().cloned());
    let incidence = enumerate_faces(&blocks)?;
    let planner_lineage: BTreeMap<&BlockSide, &LineageKey> = section
        .partition
        .design_lineage
        .as_ref()
        .ok_or("LineageUnavailable")?
        .iter()
        .map(|(side, k)| (side, k))
        .collect();
    let planner_tags: BTreeMap<&BlockSide, &String> = section
        .partition
        .certificate
        .design_faces
        .iter()
        .map(|(s, t)| (s, t))
        .collect();
    let mut faces = Vec::new();
    let mut extra = Vec::new();
    for side in &incidence.exterior {
        let (tag, lineage, domain) = if let Some(collar) = section.collar.sides.get(side) {
            collar_face(section, collar)?
        } else {
            let tag = planner_tags
                .get(side)
                .ok_or("curved_skeleton_exterior_side_without_design_face")?;
            let planned = planner_lineage.get(side).ok_or("LineageUnavailable")?;
            let (tag, lineage) = planner_face(section, tag, planned)?;
            (tag, lineage, None)
        };
        faces.push((side.clone(), tag));
        let mut fields = vec![("lineage", lineage_json(&lineage))];
        if let Some(domain) = domain {
            fields.push(("source_domain", domain));
        }
        extra.push(Json::Object(
            fields.into_iter().map(|(k, v)| (k.into(), v)).collect(),
        ));
    }
    let lower = section
        .collar
        .lower_bound
        .min(section.partition.certificate.determinant_lower_bound_mm3);
    let certificate = BracketCertificate {
        incidence,
        determinant_lower_bound_mm3: lower,
        radial_error_upper_mm: 0.0,
        design_faces: faces,
    };
    let block_count = blocks.len();
    let mut model = crate::bracket_json::encode(FAMILY, blocks, &certificate);
    let Json::Object(fields) = &mut model else {
        return Err("curved_skeleton_model_invalid");
    };
    if let Some(Json::Array(rows)) = fields.get_mut("design_faces") {
        for (row, more) in rows.iter_mut().zip(extra) {
            if let (Json::Object(row), Json::Object(more)) = (row, more) {
                row.extend(more);
            }
        }
    }
    for k in ["base_operation_id", "outer", "operations", "height_mm"] {
        fields.insert(k.into(), recipe.field(k)?.clone());
    }
    fields.insert("source_recipe_v2".into(), recipe.clone());
    fields.insert("determinant_lower_bound_mm3".into(), n(lower));
    fields.insert("hausdorff_error_upper_bound_mm".into(), n(0));
    fields.insert("partition_plan".into(), plan_json(section, block_count));
    Ok(model)
}

pub(super) fn audit(model: &Json) -> Result<Json, &'static str> {
    model.keys(&[
        "schema",
        "blocks",
        "design_faces",
        "topology",
        "determinant_lower_bound_mm3",
        "hausdorff_error_upper_bound_mm",
        "base_operation_id",
        "outer",
        "operations",
        "height_mm",
        "source_recipe_v2",
        "partition_plan",
    ])?;
    let rebuilt = super::build(model.field("source_recipe_v2")?)?;
    if &rebuilt != model {
        return Err("curved_skeleton_source_replay_mismatch");
    }
    let plan = model.field("partition_plan")?;
    let topology = model.field("topology")?;
    Ok(object([
        ("status", Json::String("valid".into())),
        ("method", Json::String(METHOD.into())),
        ("blocks", n(model.field("blocks")?.items()?.len())),
        ("collar_blocks", plan.field("collar_blocks")?.clone()),
        (
            "shared_faces",
            n(topology.field("interfaces")?.items()?.len()),
        ),
        (
            "exterior_sides",
            n(topology.field("exterior")?.items()?.len()),
        ),
        (
            "determinant_lower_bound_mm3",
            model.field("determinant_lower_bound_mm3")?.clone(),
        ),
        (
            "refinement_rounds",
            plan.field("refinement_rounds")?.clone(),
        ),
        ("hausdorff_error_upper_bound_mm", n(0)),
    ]))
}
