//! Offline section census. No dispatch or policy changes. Send one JSON
//! object per line. Each successful adapter returns an actual reopened body.
use solidcraft_trivariate::{
    interchange,
    json::{object, parse, Json},
    nurbs_body::NurbsBody,
    section_patches::{native_body_rings, quality, regular_section},
};
use std::io::{self, BufRead};

fn build(route: &str, input: &Json) -> Result<(NurbsBody, String), String> {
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
        "P1" => {
            let result = quality::refined_section(input).map_err(|e| format!("{e:?}"))?;
            let r = result.report;
            Ok((
                result.body,
                format!(
                    "{:?};{};{};{};{};{};{};{};{}",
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
        "reopen" => Ok((NurbsBody::from_json(input)?, route.into())),
        _ => Err("unknown comparison route".into()),
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let route = std::env::args().nth(1).ok_or("expected adapter")?;
    for line in io::stdin().lock().lines() {
        let input = parse(&line?)?;
        let answer = match build(&route, &input) {
            Ok((body, method)) => {
                let saved = body.to_json();
                let reopened = NurbsBody::from_json(&parse(&saved.to_string())?)?;
                reopened.validate_interface_orientation()?;
                assert_eq!(body, reopened, "native round trip");
                object([("body", saved), ("method", Json::String(method))])
            }
            Err(e) if route != "reopen" => object([("refusal", Json::String(e))]),
            Err(e) => return Err(e.into()),
        };
        println!("{answer}");
    }
    Ok(())
}
