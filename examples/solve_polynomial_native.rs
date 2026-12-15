//! Independent polynomial Q2 displacement on replayed native geometry.
use solidcraft_trivariate::{
    json::parse,
    mechanical_job::{
        solve_certified_polynomial_native_at_h_level, solve_polynomial_native, SingularQuadrature,
    },
};
use std::io::Write;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [feature, job, result, options @ ..] = args.as_slice() else {
        return Err("usage: solve_polynomial_native FEATURE JOB NEW_RESULT [--certified auto|graded|tensor] [--h-level N | --subdivisions N] [--auto-continuity | --thb X Y Z FREE_TARGET] [--stiffness] [--desktop]".into());
    };
    let feature = parse(&std::fs::read_to_string(feature)?)?;
    let job = parse(&std::fs::read_to_string(job)?)?;
    let mut rule = None;
    let mut h_level = 0usize;
    let mut h_level_given = false;
    let mut subdivisions = None;
    let mut thb = None;
    let mut desktop = false;
    let mut auto = false;
    let mut diagnostics = false;
    let mut i = 0;
    while i < options.len() {
        match options[i].to_str() {
            Some("--desktop") => {
                desktop = true;
                i += 1;
            }
            Some("--certified") if i + 1 < options.len() => {
                rule = Some(match options[i + 1].to_str() {
                    Some("auto") => SingularQuadrature::Auto,
                    Some("graded") => SingularQuadrature::Graded,
                    Some("tensor") => SingularQuadrature::Tensor,
                    _ => return Err("expected auto, graded or tensor quadrature".into()),
                });
                i += 2;
            }
            Some("--subdivisions") if i + 1 < options.len() && subdivisions.is_none() => {
                subdivisions = Some(
                    options[i + 1]
                        .to_str()
                        .ok_or("invalid subdivisions")?
                        .parse::<usize>()?,
                );
                i += 2;
            }
            Some("--h-level") if i + 1 < options.len() => {
                h_level = options[i + 1]
                    .to_str()
                    .ok_or("h level must be an integer")?
                    .parse()?;
                h_level_given = true;
                i += 2;
            }
            Some("--thb") if i + 4 < options.len() && thb.is_none() => {
                let arg = |k: usize| options[i + k].to_str().ok_or("invalid THB parameter");
                thb = Some((
                    [arg(1)?.parse()?, arg(2)?.parse()?, arg(3)?.parse()?],
                    arg(4)?.parse()?,
                ));
                i += 5;
            }
            Some("--auto-continuity") if !auto => {
                auto = true;
                i += 1;
            }
            Some("--stiffness") if !diagnostics => {
                diagnostics = true;
                i += 1;
            }
            _ => return Err("unknown polynomial solve options".into()),
        }
    }
    if desktop && (rule.is_none() || subdivisions.is_some() || thb.is_some()) {
        return Err("desktop requires certified uniform refinement".into());
    }
    if subdivisions.is_some() && (rule.is_none() || h_level_given) {
        return Err("subdivisions require --certified and exclude --h-level".into());
    }
    let output = if let Some((focus, target)) = thb {
        if auto || diagnostics {
            return Err("THB excludes auto-continuity and stiffness output".into());
        }
        solidcraft_trivariate::mechanical_job::solve_certified_thb(
            &feature,
            &job,
            rule.ok_or("THB needs certified")?,
            subdivisions.ok_or("THB needs subdivisions")?,
            focus,
            target,
        )?
    } else {
        match rule {
            Some(rule) if subdivisions.is_some() => {
                solidcraft_trivariate::mechanical_job::solve_certified_subdivisions(
                    &feature,
                    &job,
                    rule,
                    subdivisions.unwrap(),
                    diagnostics,
                    auto,
                )?
            }
            None if auto || h_level_given || diagnostics => {
                return Err("h refinement and stiffness diagnostics require --certified".into())
            }
            None => solve_polynomial_native(&feature, &job)?,
            Some(rule) => match (if desktop && auto {
                solidcraft_trivariate::mechanical_job::solve_desktop_auto
            } else if desktop {
                solidcraft_trivariate::mechanical_job::solve_desktop_polynomial
            } else if auto {
                solidcraft_trivariate::mechanical_job::solve_certified_auto_continuity
            } else {
                solve_certified_polynomial_native_at_h_level
            })(&feature, &job, rule, h_level, diagnostics)
            {
                Ok(result) => result,
                Err(
                    error @ ("native conforming span extraction failed or exceeded cell budget"
                    | "uniform h refinement exceeds certified cell budget"),
                ) => {
                    let body =
                        solidcraft_trivariate::section_patches::NativeFeature::from_json(&feature)?
                            .definition_body()?;
                    let budget = job.field("plan")?.field("max_cells")?.number::<usize>()?;
                    let shape = body.conforming_partition_shape(budget)?;
                    let initial: usize = shape.values().map(|s| s.iter().product::<usize>()).sum();
                    return Err(format!(
                        "{error}: {initial} conforming cells at h0, h={h_level}, limit={budget}"
                    )
                    .into());
                }
                Err(error) => return Err(error.into()),
            },
        }
    };
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(result)?
        .write_all(output.to_string().as_bytes())?;
    Ok(())
}
