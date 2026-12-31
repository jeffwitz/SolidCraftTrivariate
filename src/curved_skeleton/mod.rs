//! Rational NURBS sketch sections for `sketch_layers_v2` recipes with
//! Boolean operations. The outer loop may be any closed chain of
//! positive-weight rational Bezier spans (degree 1-5, convex or not); curved
//! operation loops are full-height removals; exact integer polygons may be
//! used for every operation.
//!
//! Topology inside the material comes from the existing polygon planner, run
//! on exact polygons: exact loops verbatim and, for curved loops, an offset
//! polygon on the material side. The band between each curve and its offset
//! polygon is a collar of exact rational blocks (`cells`). Acceptance requires
//! exact boundary certificates (`validity`), a positive Bernstein Jacobian
//! bound for every collar block and a conforming incidence. Failing spans are
//! bisected exactly and the section is re-planned within a fixed budget.

mod cells;
mod input;
mod model;
mod validity;
pub(crate) use cells::orientation as loop_orientation;
pub(crate) use validity::{hull, joint, separated};

use crate::json::Json;
pub(crate) use cells::integral as integral_controls;
pub(crate) use cells::{choose_scale, coons, euclid};
pub(crate) use input::{admits, consistent_gauge, nurbs_entity, Operation, SourceRef};

/// Column assembly alone accepts a raised addition. Keep ordinary intake strict.
pub(crate) fn column_input(recipe: &Json) -> Result<Sketch, &'static str> {
    input::parse_intervals(recipe, true)
}
pub(crate) use input::{decimal, parse_section, Loop, Sketch, Span};
use std::collections::BTreeSet;

/// Check the exact span weights, identities and projective closure of a persisted cutter.
pub(crate) fn validate_profile(contour: &Json) -> Result<(), &'static str> {
    contour.keys(&["id", "nurbs_entities"])?;
    profile_loop(contour).map(|_| ())
}

pub(crate) fn profile_loop(contour: &Json) -> Result<Loop, &'static str> {
    input::contour(contour, &[])
}

pub(crate) const METHOD: &str = "exact_nurbs_collar_on_polygon_planner";
const MAX_ROUNDS: usize = 8;
const MIN_LOOP_SPANS: usize = 4;
const MAX_LOOP_SPANS: usize = 64;
/// Collar band widths, as fractions of the shortest chord of the loop.
const BAND_FACTORS: [f64; 4] = [0.4, 0.2, 0.1, 0.05];

fn loop_spans(sketch: &mut input::Sketch, l: usize) -> &mut Vec<input::Span> {
    if l == 0 {
        &mut sketch.outer.spans
    } else {
        &mut sketch.operations[l - 1].contour.spans
    }
}

/// Bisect the selected spans of curved loops. Exact polygon loops are never
/// refined: a conflict confined to them is a refusal.
fn bisect(
    sketch: &mut input::Sketch,
    selected: &BTreeSet<cells::SpanKey>,
) -> Result<(), &'static str> {
    let curved: Vec<bool> = cells::loops(sketch)
        .iter()
        .map(|l| cells::is_curved(l))
        .collect();
    if !selected.iter().any(|(l, _)| curved[*l]) {
        return Err("curved_skeleton_boundary_not_certified");
    }
    for l in 0..1 + sketch.operations.len() {
        if !curved[l] {
            continue;
        }
        let spans = loop_spans(sketch, l);
        let mut refined = Vec::with_capacity(spans.len() * 2);
        for (s, span) in spans.iter().enumerate() {
            if selected.contains(&(l, s)) {
                refined.extend(input::bisect(span));
            } else {
                refined.push(span.clone());
            }
        }
        if refined.len() > MAX_LOOP_SPANS {
            return Err("curved_skeleton_span_budget_exceeded");
        }
        *spans = refined;
    }
    Ok(())
}

fn minimum_spans(sketch: &mut input::Sketch) -> Result<(), &'static str> {
    loop {
        let short: BTreeSet<cells::SpanKey> = cells::loops(sketch)
            .iter()
            .enumerate()
            .filter(|(_, spans)| cells::is_curved(spans) && spans.len() < MIN_LOOP_SPANS)
            .flat_map(|(l, spans)| (0..spans.len()).map(move |s| (l, s)))
            .collect();
        if short.is_empty() {
            return Ok(());
        }
        bisect(sketch, &short)?;
    }
}

/// Certify disjoint simple operation boundaries and their nesting in the stock
/// by the endpoint-polygon homotopy used by the curved-section planner.
pub(crate) fn certify_separate_cut_loops(recipe: &Json) -> Result<(), &'static str> {
    separated_section(recipe).map(|_| ())
}

/// The exact refinement whose polygonal homotopy certifies loop orientation.
pub(crate) fn separated_section(recipe: &Json) -> Result<Sketch, &'static str> {
    certify_separation(input::parse_section(recipe)?)
}

/// A partial removal needs an interior footprint before face probes can
/// classify material by layer. Prove each footprint against the stock alone:
/// other operations may be nested or occupy different height intervals.
/// Only the proof copy is refined, preserving the authored spans for replay.
pub(crate) fn certify_partial_removals(sketch: &Sketch) -> Result<(), &'static str> {
    use num_traits::Zero;
    for op in &sketch.operations {
        if op.add || (op.z[0].is_zero() && op.z[1] == sketch.height) {
            continue;
        }
        certify_separation(Sketch {
            base_operation_id: sketch.base_operation_id.clone(),
            outer: sketch.outer.clone(),
            height: sketch.height.clone(),
            operations: vec![op.clone()],
        })
        .map_err(|_| "section_partial_cut_not_certified_inside_stock")?;
    }
    Ok(())
}

pub(crate) fn certify_separation(sketch: Sketch) -> Result<Sketch, &'static str> {
    let sketch = disjoint_boundaries(sketch)?;
    validity::separate_holes(&sketch)?;
    Ok(sketch)
}

/// Prove the common homotopy before classifying a possibly nested arrangement.
pub(crate) fn disjoint_boundaries(sketch: Sketch) -> Result<Sketch, &'static str> {
    prove_boundary(sketch, false)
}

pub(crate) fn simple_outline(sketch: Sketch) -> Result<Sketch, &'static str> {
    if !sketch.operations.is_empty() {
        return Err("single outline required");
    }
    prove_boundary(sketch, true)
}

fn prove_boundary(mut sketch: Sketch, outline: bool) -> Result<Sketch, &'static str> {
    minimum_spans(&mut sketch)?;
    loop {
        let mut conflicts = if outline {
            validity::outline_conflicts(&sketch)
        } else {
            validity::conflicts(&sketch)
        };
        conflicts.extend(validity::uncertified_simple_spans(&sketch));
        if conflicts.is_empty() {
            return Ok(sketch);
        }
        bisect(&mut sketch, &conflicts)?;
    }
}

/// The D8 operator consumes exact integer polygons. No rounding, curved
/// proxy or host fallback inside the polygonal candidate search.
pub(crate) fn support_job(
    sketch: &Sketch,
) -> Result<crate::sketch_layers::SketchLayers, &'static str> {
    if cells::loops(sketch)
        .iter()
        .any(|loop_| cells::is_curved(loop_))
    {
        return Err("not an integer polygonal section");
    }
    cells::choose_scale(sketch)?;
    let scale = crate::sketch_corner_supports::SUPPORT_GRID.into();
    let loops = cells::planner_polygons(sketch, &scale, 1.0)?.ok_or("missing support polygons")?;
    cells::job(sketch, &loops, &1.into())
}

/// Endpoint homotopy only: a reserve still has to clear the original hulls.
pub(crate) fn endpoint_job(
    sketch: &Sketch,
) -> Result<crate::sketch_layers::SketchLayers, &'static str> {
    choose_scale(sketch)?;
    let scale = crate::sketch_corner_supports::SUPPORT_GRID.into();
    let loops = cells::loops(sketch)
        .iter()
        .map(|l| cells::exact_polygon(l, &scale))
        .collect::<Result<Vec<_>, _>>()?;
    cells::job(sketch, &loops, &1.into())
}

pub(crate) struct Section {
    pub sketch: input::Sketch,
    pub scale: num_bigint::BigInt,
    pub polygons: Vec<Vec<[i32; 2]>>,
    pub partition: crate::sketch_layers::Partition,
    pub collar: cells::Collar,
    pub rounds: usize,
}

fn plan_section(recipe: &Json) -> Result<Section, &'static str> {
    let mut sketch = input::parse(recipe)?;
    cells::check_one_sided(&sketch)?;
    minimum_spans(&mut sketch)?;
    let scale = cells::choose_scale(&sketch)?;
    for rounds in 0..MAX_ROUNDS {
        loop {
            let conflicts = validity::conflicts(&sketch);
            if conflicts.is_empty() {
                break;
            }
            bisect(&mut sketch, &conflicts)?;
        }
        let mut planned = None;
        let mut first_error = None;
        let mut blocked = BTreeSet::new();
        for factor in BAND_FACTORS {
            let Some(polygons) = cells::planner_polygons(&sketch, &scale, factor)? else {
                continue;
            };
            let clear = validity::clearance(&sketch, &polygons, &scale);
            if !clear.is_empty() {
                blocked = clear;
                continue;
            }
            if let Err(e) = validity::nesting(&sketch, &polygons, &scale) {
                first_error.get_or_insert(e);
                continue;
            }
            match crate::sketch_layers::partition(&cells::job(&sketch, &polygons, &scale)?) {
                Ok(p) => {
                    planned = Some((polygons, p));
                    break;
                }
                Err(e) => {
                    first_error.get_or_insert(e);
                }
            }
        }
        let Some((polygons, partition)) = planned else {
            if !blocked.is_empty() {
                bisect(&mut sketch, &blocked)?;
                continue;
            }
            return Err(first_error.unwrap_or("curved_skeleton_offset_polygon_unavailable"));
        };
        let collar = cells::collars(&sketch, &polygons, &scale, &partition.blocks)?;
        if !collar.failed.is_empty() {
            let failed = collar.failed.clone();
            bisect(&mut sketch, &failed)?;
            continue;
        }
        return Ok(Section {
            sketch,
            scale,
            polygons,
            partition,
            collar,
            rounds,
        });
    }
    Err("curved_skeleton_refinement_budget_exhausted")
}

pub(crate) fn build(recipe: &Json) -> Result<Json, &'static str> {
    let section = plan_section(recipe)?;
    model::encode(recipe, &section)
}

pub(crate) fn plan(recipe: &Json) -> Result<Json, &'static str> {
    build(recipe)?.field("partition_plan").cloned()
}

pub(crate) fn audit(model: &Json) -> Result<Json, &'static str> {
    model::audit(model)
}

/// Model produced by this route.
pub(crate) fn owns_model(model: &Json) -> bool {
    model
        .field("partition_plan")
        .and_then(|p| p.field("method"))
        .and_then(Json::text)
        .ok()
        == Some(METHOD)
}
