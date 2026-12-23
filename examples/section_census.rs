//! Offline section census. No dispatch or policy changes. Send one JSON
//! object per line. Each successful adapter returns an actual reopened body.
use solidcraft_trivariate::{
    interchange,
    json::{object, parse, Json},
    nurbs_body::NurbsBody,
    section_patches::{native_body_rings, quality, regular_section, search},
};
use std::io::{self, BufRead};

fn replay(input: &Json, initial: &mut Option<NurbsBody>) -> Result<(NurbsBody, String), String> {
    let old = input.field("old")?;
    let new = input.field("new")?;
    let plan = search::plan_with_bridges(old).map_err(|e| format!("plan: {e:?}"))?;
    let handle = plan.realization;
    let saved = plan.refined.body.to_json();
    let current = NurbsBody::from_json(&parse(&saved.to_string())?)?;
    assert_eq!(current, plan.refined.body);
    let edit = handle.edit(old, &current, new);
    assert_eq!(current.to_json(), saved);
    let edited = edit.map_err(|e| match e {
        search::EditError::Proof(search::Reject::Map(quality::Failure::UncertifiedVolume {
            parent,
            span,
        })) => format!("edit: volume condition at {parent} span {span}"),
        _ => format!("edit: {e:?}"),
    })?;
    let back = handle
        .edit(new, &edited.body, old)
        .map_err(|e| format!("restore: {e:?}"))?;
    assert_eq!(back, plan.refined, "restore the entire starting revision");
    *initial = Some(current);
    let r = edited.report;
    Ok((
        edited.body,
        format!(
            "{:?};{:?};{};{};{};{}",
            handle.source(),
            r.level,
            r.after,
            r.axial,
            r.angle_ceiling,
            r.volume_ceiling
        ),
    ))
}

fn build(
    route: &str,
    input: &Json,
    initial: &mut Option<NurbsBody>,
) -> Result<(NurbsBody, String), String> {
    match route {
        "legacy" => {
            let model = interchange::build(input)?;
            let method = model.field("partition_plan")?.field("method")?.text()?;
            // One logical parent per stored Bezier block, before any optional merge.
            Ok((NurbsBody::from_legacy(&model)?, method.into()))
        }
        "rings" => Ok((native_body_rings(input)?, route.into())),
        "L1" => {
            let section = regular_section(input)?;
            let h = input.field("height_mm")?.number::<i64>()?;
            let mut body = section.unit_prism().clone();
            // The common comparison is at the authored height, not unit height.
            for point in body.parents.iter_mut().flat_map(|p| &mut p.controls) {
                point[2] = point[2].checked_mul(h).ok_or("height storage overflow")?;
            }
            Ok((body, route.into()))
        }
        "P1" | "P2" | "P3" => {
            let (result, label) = if route != "P1" {
                let s = if route == "P3" {
                    search::plan_with_bridges(input)
                } else {
                    search::plan_section(input)
                }
                .map_err(|e| format!("{e:?}"))?;
                *initial = Some(s.initial);
                let win = &s.trials[s.winner];
                let first = s.trials.iter().find_map(|t| t.result.as_ref().ok());
                let other = s.trials[s.strict].result.as_ref().unwrap();
                let stats = format!(
                    ";{:?};{};{};{};{:?};{:?};{};{};{};{}",
                    win.source,
                    win.variant,
                    s.trials.len(),
                    s.trials.iter().filter(|t| t.result.is_ok()).count(),
                    s.stop,
                    other.level,
                    other.after,
                    first.map_or(0, |r| r.after),
                    s.trials
                        .iter()
                        .filter(|t| matches!(t.result, Err(search::Reject::Reserve)))
                        .count(),
                    s.strict == s.winner
                );
                (s.refined, stats)
            } else {
                (
                    quality::refined_section(input).map_err(|e| format!("{e:?}"))?,
                    String::new(),
                )
            };
            let r = result.report;
            Ok((
                result.body,
                format!(
                    "{:?};{};{};{};{};{};{};{};{}{label}",
                    r.level,
                    r.before,
                    r.after,
                    r.axial,
                    r.angle_ceiling,
                    r.volume_ceiling,
                    r.peak_parent,
                    r.peak_spans,
                    r.design_corners.len()
                ),
            ))
        }
        "P4-height" => replay(input, initial),
        "reopen" => Ok((NurbsBody::from_json(input)?, route.into())),
        _ => Err("unknown comparison route".into()),
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let route = std::env::args().nth(1).ok_or("expected adapter")?;
    for line in io::stdin().lock().lines() {
        let input = parse(&line?)?;
        if route == "bridge-sets" {
            let (sets, stop) = search::bridge_inventory(&input).map_err(|e| format!("{e:?}"))?;
            let rows = sets
                .into_iter()
                .map(|row| {
                    Json::Array(
                        row.into_iter()
                            .map(|pair| Json::Array(pair.map(Json::String).to_vec()))
                            .collect(),
                    )
                })
                .collect();
            println!(
                "{}",
                object([
                    ("sets", Json::Array(rows)),
                    ("limited", Json::Bool(stop == search::Stop::BudgetReached))
                ])
            );
            continue;
        }
        let mut initial = None;
        let answer = match build(&route, &input, &mut initial) {
            Ok((body, method)) => {
                let saved = body.to_json();
                let reopened = NurbsBody::from_json(&parse(&saved.to_string())?)?;
                reopened.validate_interface_orientation()?;
                assert_eq!(body, reopened, "native round trip");
                if let Some(untouched) = initial {
                    let coarse = untouched.to_json();
                    let before = NurbsBody::from_json(&parse(&coarse.to_string())?)?;
                    before.validate_interface_orientation()?;
                    assert_eq!(untouched, before);
                    object([
                        ("body", saved),
                        ("method", Json::String(method)),
                        ("initial", coarse),
                    ])
                } else {
                    object([("body", saved), ("method", Json::String(method))])
                }
            }
            Err(e) if route != "reopen" => object([("refusal", Json::String(e))]),
            Err(e) => return Err(e.into()),
        };
        println!("{answer}");
    }
    Ok(())
}
