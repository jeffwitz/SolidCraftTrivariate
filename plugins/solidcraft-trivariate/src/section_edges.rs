//! Vertical edge treatments on bodies built by the ring planner: the import
//! embeds a section history (`section_history_v1`); a treatment adds or
//! replaces one history step and the body is replanned by the kernel.
//! Host adapter only: no geometric construction here.

use super::*;
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::section_patches::{
    CapTreatment, CornerTarget, SectionHistory, TreatmentStep, is_history,
};

pub(super) struct SectionImport {
    feature_id: u64,
    history: SectionHistory,
}

/// STEP of a history with the history embedded for later edits.
pub(crate) fn history_step(history: &SectionHistory) -> Result<String, PluginError> {
    let step = history
        .body()
        .map_err(|e| bad("model", e))?
        .export_step_split_edges()
        .map_err(|e| bad("model", e))?;
    embed_model_in_step(&step, &history.to_json())
}

/// The selected body's import when it embeds a section history whose body
/// reproduces the import's STEP data (operand check before any edit).
pub(super) fn section_import(body: &str) -> Result<Option<SectionImport>, PluginError> {
    let raw = commands::run("model.body_features", "{}")?;
    let data: Value = serde_json::from_str(&raw).map_err(|e| bad("selection", e))?;
    let Some(features) = data["bodies"]
        .as_array()
        .and_then(|rows| rows.iter().find(|row| row["body"] == body))
        .and_then(|row| row["features"].as_array())
    else {
        return Ok(None);
    };
    let timeline = export_timeline()?;
    let Ok((id, feature)) = sole_import(features, &timeline) else {
        return Ok(None);
    };
    let Some(step) = feature["step"].as_str() else {
        return Ok(None);
    };
    let Some(model) = step_embedded_model(step)? else {
        return Ok(None);
    };
    if !is_history(&model) {
        return Ok(None);
    }
    let history = SectionHistory::from_json(&model).map_err(|e| bad("model", e))?;
    let expected = history
        .body()
        .map_err(|e| bad("model", e))?
        .export_step_split_edges()
        .map_err(|e| bad("model", e))?;
    if step_data(step).is_none() || step_data(step) != step_data(&expected) {
        return Err(bad(
            "model",
            "the stored section history does not reproduce the selected feature",
        ));
    }
    Ok(Some(SectionImport {
        feature_id: id,
        history,
    }))
}

/// Host face ordinal from a face name `F<feature>:face:<ordinal>` of this
/// import feature.
fn face_ordinal(name: &str, feature_id: u64) -> Result<usize, PluginError> {
    name.strip_prefix(&format!("F{feature_id}:face:"))
        .and_then(|n| n.parse().ok())
        .ok_or_else(|| {
            bad(
                "selection",
                format!("edge face `{name}` does not belong to the native import"),
            )
        })
}

fn operation(entry: &str, amount: f64) -> Result<EdgeOperation, PluginError> {
    let field = if entry == "fillet" {
        "radius_mm"
    } else {
        "distance_mm"
    };
    let size = quantized(amount).ok_or_else(|| {
        bad(
            field,
            "kernel edge treatment accepts at most six decimal places in millimetres",
        )
    })?;
    Ok(if entry == "fillet" {
        EdgeOperation::Fillet { radius_mm: size }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: size,
            setback_second_mm: size,
        }
    })
}

/// The amount as an exact multiple of the host quantum.
fn quantized(amount: f64) -> Option<RationalMeasure> {
    let scale = solidcraft_trivariate::tolerance::QUANTUM.denominator;
    let numerator = (amount * scale as f64).round();
    (numerator >= 1.0 && ((numerator / scale as f64) - amount).abs() <= 5e-10).then_some(
        RationalMeasure {
            numerator: numerator as i128,
            denominator: scale,
        },
    )
}

/// The edge is vertical and both its ends lie over the exact corner point
/// within the host match envelope.
fn verify_corner(edge: &EdgeRow, point: [f64; 2]) -> Result<(), PluginError> {
    let envelope =
        solidcraft_trivariate::tolerance::host_match(solidcraft_trivariate::tolerance::QUANTUM)
            .map_err(|e| bad("selection", e))?;
    let envelope = envelope.numerator as f64 / envelope.denominator as f64;
    let ok = match (edge.start, edge.end) {
        (Some(a), Some(b)) => {
            let over = |p: [f64; 3]| (p[0] - point[0]).hypot(p[1] - point[1]) <= envelope;
            over(a) && over(b) && (a[2] - b[2]).abs() > envelope
        }
        _ => false,
    };
    if !ok {
        return Err(bad(
            "selection",
            "the selected edge is not the vertical edge of the resolved sketch corner",
        ));
    }
    Ok(())
}

pub(super) fn apply(
    import: SectionImport,
    body: &str,
    entry: &str,
    amount: f64,
    edge_items: &[Value],
) -> Result<String, PluginError> {
    let SectionImport {
        feature_id,
        mut history,
    } = import;
    if edge_items.is_empty() {
        return Err(bad("selection", "Select edges of the native body."));
    }
    let edges = edges(body)?;
    let resolver = history.pick_resolver().map_err(|e| bad("model", e))?;
    // Every selected edge as (host row, two host face ordinals).
    let picked = edge_items
        .iter()
        .map(|item| {
            let index = item
                .get("index")
                .and_then(Value::as_u64)
                .ok_or_else(|| bad("selection", "a selected edge has no host index"))?;
            let edge = find_edge(&edges, index)?;
            let name = edge
                .name
                .as_deref()
                .ok_or_else(|| bad("selection", "a selected edge has no host name"))?;
            let sides = edge_face_sides(name);
            let [a, b] = sides.as_slice() else {
                return Err(bad("selection", "a selected edge must join two faces"));
            };
            Ok((
                edge,
                [face_ordinal(a, feature_id)?, face_ordinal(b, feature_id)?],
            ))
        })
        .collect::<Result<Vec<_>, PluginError>>()?;
    let operation = operation(entry, amount)?;
    let (edit, result) = if let [(edge, faces)] = picked.as_slice() {
        match resolver.resolve(*faces) {
            Ok(pick) => {
                verify_corner(edge, pick.point_mm)?;
                match pick.target {
                    CornerTarget::Corner {
                        contour,
                        first,
                        second,
                    } => (
                        "added",
                        history.push(TreatmentStep {
                            contour,
                            first,
                            second,
                            operation,
                        }),
                    ),
                    CornerTarget::Treatment(k) => ("replaced", history.replace(k, operation)),
                }
            }
            Err(_) => cap_edit(&mut history, &resolver, &picked, operation)?,
        }
    } else {
        cap_edit(&mut history, &resolver, &picked, operation)?
    };
    result.map_err(|e| {
        bad(
            "selection",
            format!("the trivariate kernel refused the {entry} ({e}); the body is unchanged"),
        )
    })?;
    let step = history_step(&history)?;
    commands::run(
        "timeline.edit",
        &json!({"feature":feature_id,"set":{"step":step}}).to_string(),
    )?;
    let selection_cleared = commands::run("select.clear", "{}").is_ok();
    // Two separate facts (owner review 2026-12-07): the engine that built
    // the body (this path rebuilds the section from its history; the native
    // parent editor `edit_cap` is not routed yet) and whether the partition
    // is still the base plan's.
    let partition_change = match history.on_base_plan() {
        Ok(true) => "unchanged",
        Ok(false) => "repartitioned",
        Err(_) => "unknown",
    };
    Ok(json!({
        "edit_engine": "section_rebuild",
        "partition_change": partition_change,
        "feature_id": feature_id, "updated": true, "kernel": "trivariate",
        "operation": entry, "treatment": edit, "treatments": history.steps().len(),
        "cap_treatments": history.caps().len(),
        "selection_cleared": selection_cleared, "planner": "rings",
        "body_status": "native", "operand_schema": solidcraft_trivariate::section_patches::HISTORY_SCHEMA
    })
    .to_string())
}

/// Horizontal edges of one cap contour: they must cover every sketch
/// entity of the contour (a whole-contour treatment) and lie in the cap
/// plane; the contour's cap treatment is added or replaced.
fn cap_edit(
    history: &mut SectionHistory,
    resolver: &solidcraft_trivariate::section_patches::PickResolver,
    picked: &[(&EdgeRow, [usize; 2])],
    operation: EdgeOperation,
) -> Result<(&'static str, Result<(), &'static str>), PluginError> {
    let mut target: Option<(String, bool)> = None;
    let mut covered = std::collections::BTreeSet::new();
    for (edge, faces) in picked {
        let pick = resolver.resolve_cap(*faces).map_err(|e| {
            bad(
                "selection",
                format!("Select one vertical edge, or every edge of one contour of a top or bottom face ({e})."),
            )
        })?;
        match &target {
            None => target = Some((pick.contour.clone(), pick.upper)),
            Some((c, u)) if *c == pick.contour && *u == pick.upper => {}
            Some(_) => {
                return Err(bad(
                    "selection",
                    "The selected edges belong to several contours or caps: treat one contour at a time.",
                ));
            }
        }
        verify_cap_edge(
            edge,
            if pick.upper {
                history.height_mm().map_err(|e| bad("model", e))?
            } else {
                0.0
            },
        )?;
        covered.insert(pick.entity);
    }
    let (contour, upper) = target.ok_or_else(|| bad("selection", "no edge selected"))?;
    let required = resolver.contour_entities(&contour);
    let missing = required.iter().filter(|e| !covered.contains(*e)).count();
    if missing > 0 {
        return Err(bad(
            "selection",
            format!(
                "Select every edge of this contour on the cap ({missing} of {} edges are missing); partial contours are not supported yet.",
                required.len()
            ),
        ));
    }
    let replaced = history
        .caps()
        .iter()
        .any(|c| c.contour == contour && c.upper == upper);
    let result = history.treat_cap(CapTreatment {
        contour,
        upper,
        operation,
    });
    Ok((if replaced { "replaced" } else { "added" }, result))
}

/// A cap edge is horizontal in the cap plane, within the host match
/// envelope.
fn verify_cap_edge(edge: &EdgeRow, z: f64) -> Result<(), PluginError> {
    let envelope =
        solidcraft_trivariate::tolerance::host_match(solidcraft_trivariate::tolerance::QUANTUM)
            .map_err(|e| bad("selection", e))?;
    let envelope = envelope.numerator as f64 / envelope.denominator as f64;
    let ok = [edge.start, edge.end]
        .iter()
        .all(|p| p.is_some_and(|p| (p[2] - z).abs() <= envelope));
    if !ok {
        return Err(bad(
            "selection",
            "a selected edge does not lie in the plane of the resolved cap",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edge(start: [f64; 3], end: [f64; 3]) -> EdgeRow {
        EdgeRow {
            index: 0,
            name: None,
            length: 0.0,
            start: Some(start),
            end: Some(end),
            mid: None,
        }
    }

    #[test]
    fn face_names_resolve_only_for_the_import_feature() {
        assert_eq!(face_ordinal("F3:face:12", 3).unwrap(), 12);
        assert!(face_ordinal("F4:face:12", 3).is_err());
        assert!(face_ordinal("F3:face:x", 3).is_err());
    }

    #[test]
    fn amounts_are_exact_multiples_of_the_quantum() {
        assert_eq!(
            quantized(0.5),
            Some(RationalMeasure {
                numerator: 500_000,
                denominator: 1_000_000
            })
        );
        assert_eq!(quantized(0.000_000_1), None);
        assert_eq!(quantized(1e-7 + 0.25), None);
    }

    #[test]
    fn only_the_vertical_edge_over_the_corner_is_accepted() {
        let corner = [40.0, 14.0];
        assert!(verify_corner(&edge([40.0, 14.0, 0.0], [40.0, 14.0, 6.0]), corner).is_ok());
        // Horizontal edge ending at the corner.
        assert!(verify_corner(&edge([40.0, 0.0, 0.0], [40.0, 14.0, 0.0]), corner).is_err());
        // Vertical edge elsewhere.
        assert!(verify_corner(&edge([40.0, 14.1, 0.0], [40.0, 14.1, 6.0]), corner).is_err());
        // Degenerate (a point).
        assert!(verify_corner(&edge([40.0, 14.0, 0.0], [40.0, 14.0, 0.0]), corner).is_err());
    }
}
