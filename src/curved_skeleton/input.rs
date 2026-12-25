//! Exact intake of `sketch_layers_v2` recipes whose loops carry rational
//! NURBS entities. Every loop becomes a closed chain of homogeneous Bezier
//! spans with one consistent homogeneous scale at shared endpoints.

use crate::exact::bezier::{multiply_linear, projectively_equal, split, Q};
use crate::exact::nurbs::{extract_clamped_bezier, NurbsExtractionError};
use crate::json::Json;
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use std::collections::BTreeSet;

pub(crate) const FAMILY: &str = "sketch_layers_v2";
const MAX_ENTITY_DEGREE: usize = 5;
const MAX_LOOP_SPANS: usize = 64;

/// Source parameter interval of a span on its entity, oriented with the span.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct SourceRef {
    pub span_index: usize,
    pub interval: [Q; 2],
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Span {
    pub entity_id: String,
    /// `None` for straight polygon edges given by integer vertices.
    pub source: Option<SourceRef>,
    /// Homogeneous `(X, Y, W)` controls in millimetres, positive weights.
    pub controls: Vec<[Q; 3]>,
    /// The span is a straight edge between exact integer-millimetre vertices.
    pub exact_line: bool,
    /// The entity is the profile of a treated vertex (explicit lineage: the
    /// entity carries a `corner_treatment` record).
    pub corner_profile: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Loop {
    pub recipe_id: String,
    pub spans: Vec<Span>,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Operation {
    pub operation_id: String,
    pub add: bool,
    pub z: [Q; 2],
    pub contour: Loop,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Sketch {
    pub base_operation_id: String,
    pub outer: Loop,
    pub operations: Vec<Operation>,
    pub height: Q,
}

/// The recipe belongs to this route: a v2 sketch with Boolean operations in
/// which at least one loop is given by rational NURBS entities.
pub(crate) fn admits(recipe: &Json) -> bool {
    if recipe.field("family").and_then(Json::text).ok() != Some(FAMILY) {
        return false;
    }
    let curved = |j: &Json| j.field("nurbs_entities").is_ok();
    let Ok(operations) = recipe.field("operations").and_then(Json::items) else {
        return false;
    };
    let outer_curved = recipe.field("outer").map(curved).unwrap_or(false);
    (outer_curved && !operations.is_empty()) || operations.iter().any(curved)
}

/// Exact decimal number token (`-12.5`, `3e-2`) as a rational.
pub(crate) fn decimal(value: &Json) -> Result<Q, &'static str> {
    let Json::Number(token) = value else {
        return Err("curved_sketch_expected_number");
    };
    let (mantissa, exponent) = match token.find(['e', 'E']) {
        Some(i) => (
            &token[..i],
            token[i + 1..]
                .parse::<i32>()
                .map_err(|_| "curved_sketch_invalid_number")?,
        ),
        None => (token.as_str(), 0),
    };
    let (negative, digits) = match mantissa.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, mantissa),
    };
    let (whole, fraction) = digits.split_once('.').unwrap_or((digits, ""));
    if whole.is_empty() && fraction.is_empty()
        || !whole
            .bytes()
            .chain(fraction.bytes())
            .all(|b| b.is_ascii_digit())
        || exponent.unsigned_abs() > 30
    {
        return Err("curved_sketch_invalid_number");
    }
    let numerator: BigInt = format!("{whole}{fraction}")
        .parse()
        .map_err(|_| "curved_sketch_invalid_number")?;
    let scale =
        exponent - i32::try_from(fraction.len()).map_err(|_| "curved_sketch_invalid_number")?;
    let ten = BigInt::from(10);
    let mut value = Q::from_integer(numerator);
    if scale >= 0 {
        value *= Q::from_integer(num_traits::pow(ten, scale as usize));
    } else {
        value /= Q::from_integer(num_traits::pow(ten, (-scale) as usize));
    }
    Ok(if negative { -value } else { value })
}

fn identity(value: &Json, code: &'static str) -> Result<String, &'static str> {
    let id = value.text()?.to_owned();
    if id.trim().is_empty() || id.len() > 128 {
        return Err(code);
    }
    Ok(id)
}

fn extraction_error(error: NurbsExtractionError) -> &'static str {
    match error {
        NurbsExtractionError::UnsupportedDegree => "curved_sketch_entity_degree_unsupported",
        NurbsExtractionError::NonPositiveWeight => "curved_sketch_weights_must_be_positive",
        NurbsExtractionError::NotClamped => "curved_sketch_curve_must_be_clamped",
        NurbsExtractionError::EmptyDomain => "curved_sketch_empty_curve_domain",
        NurbsExtractionError::CoefficientOverflow => "curved_sketch_exact_coefficients_overflow",
        NurbsExtractionError::BudgetExceeded => "curved_sketch_extraction_budget_exceeded",
        _ => "curved_sketch_invalid_curve_data",
    }
}

fn int(value: i64) -> Q {
    Q::from_integer(BigInt::from(value))
}

/// Optional lineage of a treated vertex profile:
/// `{"between": [first, second], "operation": "fillet" | "chamfer"}`.
fn corner_treatment(value: &Json) -> Result<bool, &'static str> {
    let Ok(record) = value.field("corner_treatment") else {
        value.keys(&["id", "degree", "knots", "controls"])?;
        return Ok(false);
    };
    value.keys(&["id", "degree", "knots", "controls", "corner_treatment"])?;
    record.keys(&["between", "operation"])?;
    let between = record.field("between")?.items()?;
    if between.len() != 2 {
        return Err("curved_sketch_invalid_corner_treatment");
    }
    for id in between {
        identity(id, "curved_sketch_invalid_corner_treatment")?;
    }
    match record.field("operation")?.text()? {
        "fillet" | "chamfer" => Ok(true),
        _ => Err("curved_sketch_invalid_corner_treatment"),
    }
}

pub(crate) fn nurbs_entity(value: &Json) -> Result<Vec<Span>, &'static str> {
    let corner_profile = corner_treatment(value)?;
    let entity_id = identity(value.field("id")?, "curved_sketch_invalid_entity_id")?;
    let degree: usize = value.field("degree")?.number()?;
    if !(1..=MAX_ENTITY_DEGREE).contains(&degree) {
        return Err("curved_sketch_entity_degree_unsupported");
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
                return Err("curved_sketch_control_must_be_homogeneous_xyw");
            }
            Ok([p[0].number()?, p[1].number()?, p[2].number()?])
        })
        .collect::<Result<Vec<[i64; 3]>, &'static str>>()?;
    let spans = extract_clamped_bezier(degree, &knots, &controls).map_err(extraction_error)?;
    Ok(spans
        .into_iter()
        .map(|span| Span {
            entity_id: entity_id.clone(),
            source: Some(SourceRef {
                span_index: span.source_span_index,
                interval: [int(span.interval[0]), int(span.interval[1])],
            }),
            controls: span.controls.iter().map(|c| c.map(int)).collect(),
            exact_line: false,
            corner_profile,
        })
        .collect())
}

fn polygon(value: &Json) -> Result<Vec<Span>, &'static str> {
    let vertices = value
        .field("vertices")?
        .items()?
        .iter()
        .map(|p| {
            let [x, y] = p.items()? else {
                return Err("curved_sketch_expected_xy_vertex");
            };
            Ok([x.number::<i64>()?, y.number::<i64>()?])
        })
        .collect::<Result<Vec<_>, _>>()?;
    let ids = value
        .field("entity_ids")
        .map_err(|_| "LineageUnavailable")?
        .items()?
        .iter()
        .map(|v| identity(v, "curved_sketch_invalid_entity_id"))
        .collect::<Result<Vec<_>, _>>()?;
    if vertices.len() < 3 || ids.len() != vertices.len() {
        return Err("curved_sketch_entity_id_count_mismatch");
    }
    Ok((0..vertices.len())
        .map(|i| {
            let a = vertices[i];
            let b = vertices[(i + 1) % vertices.len()];
            Span {
                entity_id: ids[i].clone(),
                source: None,
                controls: vec![
                    [int(a[0]), int(a[1]), Q::one()],
                    [int(b[0]), int(b[1]), Q::one()],
                ],
                exact_line: true,
                corner_profile: false,
            }
        })
        .collect())
}

pub(super) fn contour(value: &Json, extra: &[&str]) -> Result<Loop, &'static str> {
    let recipe_id = identity(value.field("id")?, "curved_sketch_invalid_loop_id")?;
    let mut spans = Vec::new();
    if let Ok(entities) = value.field("nurbs_entities") {
        let mut keys = vec!["id", "nurbs_entities"];
        keys.extend(extra);
        value.keys(&keys)?;
        let mut seen = BTreeSet::new();
        for entity in entities.items()? {
            let mut part = nurbs_entity(entity)?;
            if !seen.insert(part[0].entity_id.clone()) {
                return Err("curved_sketch_duplicate_entity_id");
            }
            spans.append(&mut part);
        }
    } else {
        let mut keys = vec!["id", "vertices", "entity_ids"];
        keys.extend(extra);
        value.keys(&keys)?;
        spans = polygon(value)?;
        let unique: BTreeSet<_> = spans.iter().map(|s| &s.entity_id).collect();
        if unique.len() != spans.len() {
            return Err("curved_sketch_duplicate_entity_id");
        }
    }
    if spans.is_empty() || spans.len() > MAX_LOOP_SPANS {
        return Err("curved_sketch_loop_span_budget");
    }
    Ok(Loop {
        recipe_id,
        spans: consistent_gauge(spans)?,
    })
}

/// Give consecutive spans identical homogeneous endpoints. Interior joints
/// are matched by constant rescaling; the closing joint, if still scaled, is
/// absorbed by an exact linear weight factor on the lowest-degree span.
pub(crate) fn consistent_gauge(mut spans: Vec<Span>) -> Result<Vec<Span>, &'static str> {
    let n = spans.len();
    for i in 0..n {
        let end = spans[i].controls.last().ok_or("curved_sketch_empty_span")?;
        let start = &spans[(i + 1) % n].controls[0];
        if !projectively_equal(end, start) {
            return Err("curved_sketch_entities_must_form_one_closed_loop");
        }
    }
    let seam = (0..n)
        .min_by_key(|&i| (spans[i].controls.len(), i))
        .ok_or("curved_sketch_empty_loop")?;
    spans.rotate_left((seam + 1) % n);
    for i in 1..n {
        let factor = &spans[i - 1].controls.last().unwrap()[2] / &spans[i].controls[0][2];
        for c in &mut spans[i].controls {
            for v in c.iter_mut() {
                *v *= &factor;
            }
        }
    }
    let first = spans[0].controls[0].clone();
    let last = spans[n - 1].controls.last().unwrap().clone();
    if first != last {
        let rho = &first[2] / &last[2];
        let span = &mut spans[n - 1];
        span.controls = multiply_linear(&span.controls, &Q::one(), &rho)?;
        span.exact_line = false;
    }
    let unit = spans[0].controls[0][2].clone();
    for span in &mut spans {
        for c in &mut span.controls {
            for v in c.iter_mut() {
                *v /= &unit;
            }
        }
        if span.controls.iter().any(|c| !c[2].is_positive()) {
            return Err("curved_sketch_weights_must_be_positive");
        }
    }
    Ok(spans)
}

/// Split one span exactly at its parameter midpoint.
pub(crate) fn bisect(span: &Span) -> [Span; 2] {
    let half = Q::new(BigInt::one(), BigInt::from(2));
    let (left, right) = split(&span.controls, &half);
    let sources = span.source.as_ref().map(|s| {
        let mid = (&s.interval[0] + &s.interval[1]) * &half;
        [
            SourceRef {
                span_index: s.span_index,
                interval: [s.interval[0].clone(), mid.clone()],
            },
            SourceRef {
                span_index: s.span_index,
                interval: [mid, s.interval[1].clone()],
            },
        ]
    });
    let make = |controls, source| Span {
        entity_id: span.entity_id.clone(),
        source,
        controls,
        exact_line: false,
        corner_profile: span.corner_profile,
    };
    match sources {
        Some([a, b]) => [make(left, Some(a)), make(right, Some(b))],
        None => [make(left, None), make(right, None)],
    }
}

pub(crate) fn parse(recipe: &Json) -> Result<Sketch, &'static str> {
    let sketch = parse_section(recipe)?;
    if sketch.operations.is_empty() {
        return Err("curved_sketch_requires_operations");
    }
    Ok(sketch)
}

/// Exact intake of any `sketch_layers_v2` recipe, with or without
/// operations and with polygon or NURBS loops.
pub(crate) fn parse_section(recipe: &Json) -> Result<Sketch, &'static str> {
    parse_intervals(recipe, false)
}

pub(crate) fn parse_intervals(recipe: &Json, raised: bool) -> Result<Sketch, &'static str> {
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
    let base_operation_id = identity(
        recipe
            .field("base_operation_id")
            .map_err(|_| "LineageUnavailable")?,
        "curved_sketch_invalid_operation_id",
    )?;
    let outer = contour(recipe.field("outer")?, &[])?;
    let height = decimal(recipe.field("height_mm")?)?;
    if !height.is_positive() {
        return Err("curved_sketch_invalid_height");
    }
    let mut operations = Vec::new();
    let mut ids = BTreeSet::from([base_operation_id.clone()]);
    for op in recipe.field("operations")?.items()? {
        let operation_id = identity(
            op.field("operation_id").map_err(|_| "LineageUnavailable")?,
            "curved_sketch_invalid_operation_id",
        )?;
        if !ids.insert(operation_id.clone()) {
            return Err("duplicate_or_empty_sketch_operation_id");
        }
        let add = match op.field("operation")?.text()? {
            "add" => true,
            "remove" => false,
            _ => return Err("invalid_sketch_material_operation"),
        };
        let [z0, z1] = op.field("z_interval_mm")?.items()? else {
            return Err("invalid_sketch_cut_interval");
        };
        let z = [decimal(z0)?, decimal(z1)?];
        // A through cut of raised material depends on a preceding addition.
        let extends_stock = if add {
            z[0] == height
        } else {
            z[0].is_zero()
                && operations
                    .iter()
                    .any(|o: &Operation| o.add && o.z[1] == z[1])
        };
        if z[0].is_negative() || z[0] >= z[1] || (z[1] > height && !(raised && extends_stock)) {
            return Err("invalid_sketch_cut_interval");
        }
        let contour = contour(op, &["operation_id", "operation", "z_interval_mm"])?;
        operations.push(Operation {
            operation_id,
            add,
            z,
            contour,
        });
    }
    Ok(Sketch {
        base_operation_id,
        outer,
        operations,
        height,
    })
}

#[cfg(test)]
mod corner_treatment_tests {
    use super::*;

    fn entity(id: &str, record: &str) -> Json {
        crate::json::parse(&format!(
            r#"{{"id": "{id}", "degree": 1, "knots": [0, 0, 1, 1],
                "controls": [[0, 0, 1], [2, 1, 1]]{record}}}"#
        ))
        .unwrap()
    }

    /// The profile lineage is the explicit record, never the identifier.
    #[test]
    fn corner_profiles_are_marked_by_their_record_only() {
        let named = nurbs_entity(&entity("a|b/chamfer", "")).unwrap();
        assert!(!named[0].corner_profile);
        let record = r#", "corner_treatment": {"between": ["a", "b"], "operation": "chamfer"}"#;
        let marked = nurbs_entity(&entity("edge", record)).unwrap();
        assert!(marked[0].corner_profile);
        let unknown = r#", "corner_treatment": {"between": ["a", "b"], "operation": "bevel"}"#;
        assert!(nurbs_entity(&entity("edge", unknown)).is_err());
        let short = r#", "corner_treatment": {"between": ["a"], "operation": "fillet"}"#;
        assert!(nurbs_entity(&entity("edge", short)).is_err());
    }
}
