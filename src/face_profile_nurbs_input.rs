//! Rational NURBS intake for the existing v2 sketch-layer family.
//!
//! This first slice admits one convex outer profile, with no Boolean
//! operations. Source knots and controls are retained verbatim in the model;
//! exact Bezier extraction feeds the existing curved profile-tool constructor.

use crate::{
    exact::nurbs::{extract_clamped_bezier, ExtractedBezierSpan},
    face_profile_extrusion::{self, FaceProfileExtrusion, SectionPatch},
    json::{object, Json},
    tolerance,
};
use num_bigint::BigInt;
use num_integer::Integer;
use std::collections::BTreeSet;

const FAMILY: &str = "sketch_layers_v2";
pub(crate) const METHOD: &str = "exact_nurbs_bezier_profile_tool";

struct SourceSpan {
    entity_id: String,
    extracted: ExtractedBezierSpan,
    aligned_controls: Vec<[i64; 3]>,
}

fn parse_curve(value: &Json) -> Result<(String, Vec<SourceSpan>), &'static str> {
    value.keys(&["id", "degree", "knots", "controls"])?;
    let entity_id = value.field("id")?.text()?.to_owned();
    if entity_id.trim().is_empty() || entity_id.len() > 128 {
        return Err("sketch_nurbs_invalid_entity_id");
    }
    let degree: usize = value.field("degree")?.number()?;
    if !(1..=5).contains(&degree) {
        return Err("sketch_nurbs_profile_degree_must_be_one_to_five");
    }
    let knots = value
        .field("knots")?
        .items()?
        .iter()
        .map(|v| v.number::<i64>())
        .collect::<Result<Vec<_>, _>>()?;
    let controls = value
        .field("controls")?
        .items()?
        .iter()
        .map(|v| {
            let p = v.items()?;
            if p.len() != 3 {
                return Err("sketch_nurbs_control_must_be_homogeneous_xyw");
            }
            Ok([p[0].number()?, p[1].number()?, p[2].number()?])
        })
        .collect::<Result<Vec<[i64; 3]>, &'static str>>()?;
    let extracted =
        extract_clamped_bezier(degree, &knots, &controls).map_err(|error| match error {
            crate::exact::nurbs::NurbsExtractionError::UnsupportedDegree => {
                "sketch_nurbs_profile_degree_must_be_one_to_five"
            }
            crate::exact::nurbs::NurbsExtractionError::NonPositiveWeight => {
                "sketch_nurbs_weights_must_be_positive"
            }
            crate::exact::nurbs::NurbsExtractionError::NotClamped => {
                "sketch_nurbs_curve_must_be_clamped"
            }
            crate::exact::nurbs::NurbsExtractionError::EmptyDomain => {
                "sketch_nurbs_empty_curve_domain"
            }
            crate::exact::nurbs::NurbsExtractionError::CoefficientOverflow => {
                "sketch_nurbs_exact_coefficients_overflow"
            }
            crate::exact::nurbs::NurbsExtractionError::BudgetExceeded => {
                "sketch_nurbs_extraction_budget_exceeded"
            }
            _ => "sketch_nurbs_invalid_curve_data",
        })?;
    if extracted.is_empty() {
        return Err("sketch_nurbs_empty_curve_domain");
    }
    let spans = extracted
        .into_iter()
        .map(|extracted| SourceSpan {
            entity_id: entity_id.clone(),
            aligned_controls: extracted.controls.clone(),
            extracted,
        })
        .collect();
    Ok((entity_id, spans))
}

fn homogeneous_equal(a: [i64; 3], b: [i64; 3]) -> Result<bool, &'static str> {
    Ok(crate::exact::normalize_homogeneous(&[a.map(i128::from)])?
        == crate::exact::normalize_homogeneous(&[b.map(i128::from)])?)
}

fn domain_pair(numerator: i128, denominator: i128) -> Json {
    let n = BigInt::from(numerator);
    let d = BigInt::from(denominator);
    let gcd = n.gcd(&d);
    object([
        ("numerator", Json::Number((&n / &gcd).to_string())),
        ("denominator", Json::Number((&d / &gcd).to_string())),
    ])
}

fn source_domain(span: &SourceSpan, upper_half: bool, reversed: bool) -> Json {
    let [lo, hi] = span.extracted.interval;
    let lo2 = i128::from(lo) * 2;
    let hi2 = i128::from(hi) * 2;
    let mid2 = i128::from(lo) + i128::from(hi);
    let (a, b) = if upper_half { (mid2, hi2) } else { (lo2, mid2) };
    let (start, end) = if reversed { (b, a) } else { (a, b) };
    object([
        ("entity_id", Json::String(span.entity_id.clone())),
        (
            "source_span_index",
            Json::Number(span.extracted.source_span_index.to_string()),
        ),
        (
            "source_interval",
            Json::Array(vec![domain_pair(lo2, 2), domain_pair(hi2, 2)]),
        ),
        (
            "oriented_subinterval",
            Json::Array(vec![domain_pair(start, 2), domain_pair(end, 2)]),
        ),
        ("orientation_reversed", Json::Bool(reversed)),
    ])
}

fn parse_source(recipe: &Json) -> Result<(String, Vec<SourceSpan>, String, f64), &'static str> {
    recipe.keys(&[
        "family",
        "base_operation_id",
        "outer",
        "operations",
        "height_mm",
    ])?;
    if recipe.field("family")?.text()? != FAMILY {
        return Err("not_sketch_layers_v2");
    }
    let operation_id = recipe.field("base_operation_id")?.text()?.to_owned();
    if operation_id.trim().is_empty() || operation_id.len() > 128 {
        return Err("sketch_nurbs_invalid_operation_id");
    }
    let outer = recipe.field("outer")?;
    outer.keys(&["id", "nurbs_entities"])?;
    let outer_id = outer.field("id")?.text()?.to_owned();
    if outer_id.trim().is_empty() {
        return Err("sketch_nurbs_invalid_loop_id");
    }
    let operations = recipe.field("operations")?.items()?;
    if !operations.is_empty() {
        return Err("sketch_nurbs_profile_operations_not_supported");
    }
    let mut entities = BTreeSet::new();
    let mut spans = Vec::new();
    for curve in outer.field("nurbs_entities")?.items()? {
        let (id, mut source) = parse_curve(curve)?;
        if !entities.insert(id) {
            return Err("sketch_nurbs_duplicate_entity_id");
        }
        spans.append(&mut source);
    }
    if spans.len() < 3 {
        return Err("sketch_nurbs_profile_requires_three_bezier_spans");
    }
    for i in 0..spans.len() {
        let end = *spans[i]
            .extracted
            .controls
            .last()
            .ok_or("sketch_nurbs_empty_span")?;
        let start = spans[(i + 1) % spans.len()].extracted.controls[0];
        if !homogeneous_equal(end, start)? {
            return Err("sketch_nurbs_entities_must_form_one_closed_loop");
        }
    }
    let needs_alignment = spans.iter().enumerate().any(|(i, span)| {
        span.extracted.controls.last() != spans[(i + 1) % spans.len()].extracted.controls.first()
    });
    if needs_alignment {
        let original = spans
            .iter()
            .map(|s| s.extracted.clone())
            .collect::<Vec<_>>();
        let aligned = crate::exact::nurbs::align_endpoint_weights(&original)
            .map_err(|_| "sketch_nurbs_endpoint_weight_alignment_refused")?;
        for (span, adjusted) in spans.iter_mut().zip(aligned) {
            span.aligned_controls = adjusted.controls;
        }
    }
    let height: f64 = recipe.field("height_mm")?.number()?;
    if !height.is_finite() || height <= 0.0 {
        return Err("sketch_nurbs_invalid_height");
    }
    Ok((outer_id, spans, operation_id, height))
}

fn is_rational_v2(recipe: &Json) -> bool {
    recipe.field("family").and_then(Json::text).ok() == Some(FAMILY)
        && recipe
            .field("outer")
            .and_then(|v| v.field("nurbs_entities"))
            .is_ok()
}

fn build_exact_profile(
    request: &FaceProfileExtrusion,
    exact_rows: &[Vec<[i64; 3]>],
    operation_id: &str,
    entity_ids: &[String],
    source_span_indices: &[usize],
) -> Result<Json, &'static str> {
    crate::face_profile_lineage::validate_identity(operation_id)?;
    if request.operation != "tool"
        || exact_rows.len() != request.spans.len()
        || entity_ids.len() != request.spans.len()
        || source_span_indices.len() != request.spans.len()
    {
        return Err("LineageUnavailable");
    }
    for id in entity_ids {
        crate::face_profile_lineage::validate_identity(id)?;
    }
    if face_profile_extrusion::frame_rounding_bound(request)? > request.tolerance * 0.25 {
        return Err("face_frame_rationalization_exceeds_declared_tolerance");
    }
    let (ring, core) = face_profile_extrusion::curved_ring_section_with_exact_entities(
        &request.spans,
        exact_rows,
        entity_ids,
        request.tolerance,
    )
    .map_err(|error| match error {
        "profile_kernel_sectors_must_have_positive_turn"
        | "profile_vertices_have_no_strict_common_kernel_center"
        | "profile_boundary_must_wind_once_around_kernel"
        | "profile_span_control_hull_crosses_its_kernel_sector"
        | "profile_boundary_self_intersects" => {
            "sketch_nurbs_profile_requires_convex_common_kernel"
        }
        other => other,
    })?;
    for span in &request.spans {
        for h in span {
            let p = [h[0] / h[2], h[1] / h[2]];
            if (0..2).any(|k| p[k] <= request.bounds[k][0] || p[k] >= request.bounds[k][1]) {
                return Err("profile_control_hull_must_be_strictly_inside_stock_face");
            }
        }
    }
    let mut blocks = [
        face_profile_extrusion::lift_sections(&ring, request.depth, request.frame, false)?,
        face_profile_extrusion::lift_sections(&core, request.depth, request.frame, false)?,
    ]
    .concat();
    for (i, block) in blocks.iter_mut().enumerate() {
        block.id = format!("profile_tool_{i}");
    }
    let span_count = entity_ids.len();
    let metadata = ring
        .iter()
        .enumerate()
        .map(|(i, patch)| {
            let source_row = if patch.source_orientation_reversed {
                span_count - 1 - i / 2
            } else {
                i / 2
            };
            let source_half_upper = if patch.source_orientation_reversed {
                !patch.source_half_upper
            } else {
                patch.source_half_upper
            };
            object([
                ("block", Json::String(blocks[i].id.clone())),
                ("source_row", Json::Number(source_row.to_string())),
                (
                    "source_entity_id",
                    Json::String(entity_ids[source_row].clone()),
                ),
                (
                    "source_span_index",
                    Json::Number(source_span_indices[source_row].to_string()),
                ),
                ("source_half_upper", Json::Bool(source_half_upper)),
                (
                    "orientation_reversed",
                    Json::Bool(patch.source_orientation_reversed),
                ),
            ])
        })
        .collect::<Vec<_>>();
    let sources = ring
        .iter()
        .chain(core.iter())
        .map(|patch: &SectionPatch| (patch.source_entity_id.clone(), patch.source_side_upper))
        .collect::<Vec<_>>();
    let mut model = face_profile_extrusion::encode_profile(
        request,
        blocks,
        &sources,
        Some((operation_id, entity_ids)),
    )?;
    let Json::Object(fields) = &mut model else {
        return Err("face_profile_model_invalid");
    };
    fields.insert("source_patch_metadata".into(), Json::Array(metadata));
    Ok(model)
}

fn compile(recipe: &Json) -> Result<(Json, Vec<SourceSpan>), &'static str> {
    let (outer_id, spans, operation_id, height) = parse_source(recipe)?;
    let exact_rows = spans
        .iter()
        .map(|s| s.aligned_controls.clone())
        .collect::<Vec<_>>();
    let max_coefficient = exact_rows
        .iter()
        .flatten()
        .flatten()
        .map(|v| (i128::from(*v)).unsigned_abs())
        .max()
        .unwrap_or(1) as f64;
    let projective_scale = (max_coefficient / 1_000_000.0).max(1.0);
    let floating_spans = exact_rows
        .iter()
        .map(|row| {
            row.iter()
                .map(|p| p.map(|v| v as f64 / projective_scale))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let projected = floating_spans
        .iter()
        .flatten()
        .map(|p| [p[0] / p[2], p[1] / p[2]])
        .collect::<Vec<_>>();
    if projected
        .iter()
        .any(|p| !p[0].is_finite() || !p[1].is_finite())
    {
        return Err("sketch_nurbs_profile_projection_overflow");
    }
    let extent = projected
        .iter()
        .fold(1.0_f64, |m, p| m.max(p[0].abs()).max(p[1].abs()));
    let margin = extent.max(1.0);
    let bounds = [
        [
            projected.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min) - margin,
            projected
                .iter()
                .map(|p| p[0])
                .fold(f64::NEG_INFINITY, f64::max)
                + margin,
        ],
        [
            projected.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min) - margin,
            projected
                .iter()
                .map(|p| p[1])
                .fold(f64::NEG_INFINITY, f64::max)
                + margin,
        ],
    ];
    let request = FaceProfileExtrusion {
        spans: floating_spans,
        bounds,
        thickness: height,
        depth: height,
        operation: "tool".into(),
        frame: [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        tolerance: tolerance::approx_mm(),
    };
    let entity_ids = spans
        .iter()
        .map(|s| s.entity_id.clone())
        .collect::<Vec<_>>();
    let source_span_indices = spans
        .iter()
        .map(|s| s.extracted.source_span_index)
        .collect::<Vec<_>>();
    let profile = build_exact_profile(
        &request,
        &exact_rows,
        &operation_id,
        &entity_ids,
        &source_span_indices,
    )
    .map_err(|error| match error {
        "profile_kernel_sectors_must_have_positive_turn"
        | "profile_vertices_have_no_strict_common_kernel_center"
        | "profile_boundary_must_wind_once_around_kernel"
        | "profile_span_control_hull_crosses_its_kernel_sector"
        | "profile_boundary_self_intersects" => {
            "sketch_nurbs_profile_requires_convex_common_kernel"
        }
        other => other,
    })?;
    let mut fields = match profile {
        Json::Object(fields) => fields,
        _ => return Err("face_profile_model_invalid"),
    };
    let metadata = fields
        .remove("source_patch_metadata")
        .ok_or("face_profile_source_metadata_missing")?;
    let Json::Array(metadata_rows) = metadata else {
        return Err("face_profile_source_metadata_invalid");
    };
    let reversed = metadata_rows
        .first()
        .ok_or("face_profile_source_metadata_missing")?
        .field("orientation_reversed")?
        .bool()?;
    fields.remove("source_recipe");
    fields.insert("schema".into(), Json::String(FAMILY.into()));
    fields.insert("base_operation_id".into(), Json::String(operation_id));
    fields.insert("outer".into(), recipe.field("outer")?.clone());
    fields.insert("operations".into(), Json::Array(Vec::new()));
    fields.insert("height_mm".into(), recipe.field("height_mm")?.clone());
    fields.insert("source_recipe_v2".into(), recipe.clone());
    let mut source_map = Vec::new();
    for row in &metadata_rows {
        let source_index: usize = row.field("source_row")?.number()?;
        let source = spans
            .get(source_index)
            .ok_or("face_profile_source_row_out_of_range")?;
        source_map.push(object([
            ("block", row.field("block")?.clone()),
            (
                "source_domain",
                source_domain(
                    source,
                    row.field("source_half_upper")?.bool()?,
                    row.field("orientation_reversed")?.bool()?,
                ),
            ),
        ]));
    }
    if let Some(Json::Array(faces)) = fields.get_mut("design_faces") {
        for face in faces {
            let Json::Object(face_fields) = face else {
                return Err("face_profile_design_face_invalid");
            };
            let block = face_fields
                .get("block")
                .ok_or("face_profile_design_face_block_missing")?
                .text()?;
            if let Some(row) = source_map
                .iter()
                .find(|row| row.field("block").and_then(Json::text).ok() == Some(block))
            {
                let lineage = face_fields
                    .get("lineage")
                    .ok_or("face_profile_design_face_lineage_missing")?;
                if lineage.field("role")?.text()? == "lateral" {
                    face_fields.insert("source_domain".into(), row.field("source_domain")?.clone());
                }
            }
        }
    }
    let plan = object([
        ("method", Json::String(METHOD.into())),
        (
            "source_bezier_span_count",
            Json::Number(spans.len().to_string()),
        ),
        (
            "curved_boundary_patch_count",
            Json::Number((2 * spans.len()).to_string()),
        ),
        ("orientation_reversed", Json::Bool(reversed)),
        ("source_domain_map", Json::Array(source_map)),
        ("source_loop_id", Json::String(outer_id)),
    ]);
    fields.insert("partition_plan".into(), plan);
    Ok((Json::Object(fields), spans))
}

pub(crate) fn build(recipe: &Json) -> Result<Json, &'static str> {
    compile(recipe).map(|(model, _)| model)
}

pub(crate) fn plan(recipe: &Json) -> Result<Json, &'static str> {
    let (model, _) = compile(recipe)?;
    model.field("partition_plan").cloned()
}

pub(crate) fn audit(model: &Json) -> Result<Json, &'static str> {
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
    let recipe = model.field("source_recipe_v2")?;
    let (rebuilt, spans) = compile(recipe)?;
    if &rebuilt != model {
        return Err("sketch_nurbs_source_replay_mismatch");
    }
    Ok(object([
        ("status", Json::String("valid".into())),
        ("method", Json::String(METHOD.into())),
        (
            "source_bezier_span_count",
            Json::Number(spans.len().to_string()),
        ),
        (
            "curved_boundary_patch_count",
            Json::Number((2 * spans.len()).to_string()),
        ),
    ]))
}

pub(crate) fn dispatch_build(recipe: &Json) -> Option<Result<Json, &'static str>> {
    if crate::curved_skeleton::admits(recipe) {
        return Some(crate::curved_skeleton::build(recipe));
    }
    is_rational_v2(recipe).then(|| build(recipe))
}

pub(crate) fn dispatch_plan(recipe: &Json) -> Option<Result<Json, &'static str>> {
    if crate::curved_skeleton::admits(recipe) {
        return Some(crate::curved_skeleton::plan(recipe));
    }
    is_rational_v2(recipe).then(|| plan(recipe))
}

pub(crate) fn dispatch_audit(model: &Json) -> Option<Result<Json, &'static str>> {
    if crate::curved_skeleton::owns_model(model) {
        return Some(crate::curved_skeleton::audit(model));
    }
    (model.field("schema").and_then(Json::text).ok() == Some(FAMILY)
        && model.field("source_recipe_v2").is_ok())
    .then(|| audit(model))
}
