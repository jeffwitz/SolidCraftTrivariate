//! Small public-API runner for the independent planar offset corpus.
//!
//! The tab-separated transport is produced by
//! `tests/references/run_edge_offset_native.py`; no geometry is implemented
//! here. Each input record is `id<TAB>degree<TAB>u0<TAB>u1<TAB>distance<TAB>
//! side<TAB>bound<TAB>depth<TAB>xw,yw,zw,w..., with exact rational scalars.

use solidcraft_trivariate::edge_ops::curves::RationalBezierSpan;
use solidcraft_trivariate::edge_ops::offset::{
    offset_planar_bezier, OffsetKind, OffsetRefusal, OffsetRequest, OffsetSide,
};
use solidcraft_trivariate::edge_ops::offset_approx::{
    approximate_planar_bezier, ApproximationRequest,
};
use solidcraft_trivariate::edge_ops::RationalMeasure;
use std::env;
use std::fs;
use std::process::ExitCode;

fn rational(text: &str) -> Result<RationalMeasure, String> {
    let (n, d) = text.split_once('/').unwrap_or((text, "1"));
    let numerator = n.parse::<i128>().map_err(|e| e.to_string())?;
    let denominator = d.parse::<i128>().map_err(|e| e.to_string())?;
    if denominator <= 0 {
        return Err(format!("non-positive denominator in {text}"));
    }
    Ok(RationalMeasure {
        numerator,
        denominator,
    })
}

fn rational_control(text: &str) -> Result<[i128; 4], String> {
    let values: Vec<i128> = text
        .split(',')
        .map(|part| {
            let value = rational(part)?;
            if value.denominator != 1 {
                return Err(format!("control {text} is not integer-scaled"));
            }
            Ok(value.numerator)
        })
        .collect::<Result<_, String>>()?;
    values
        .try_into()
        .map_err(|_| format!("control {text} must have four entries"))
}

fn exact_refusal_precludes_approximation(refusal: OffsetRefusal) -> bool {
    !matches!(
        refusal,
        OffsetRefusal::NormalLengthNotPolynomialSquare
            | OffsetRefusal::DegreeBudgetExceeded
            | OffsetRefusal::StoredCoefficientOverflow
    )
}

fn process(line: &str) -> Result<String, String> {
    let fields: Vec<&str> = line.split('\t').collect();
    if fields.len() < 10 {
        return Err("record needs at least two controls".into());
    }
    let id = fields[0];
    let degree = fields[1].parse::<usize>().map_err(|e| e.to_string())?;
    let interval = [rational(fields[2])?, rational(fields[3])?];
    let distance_mm = rational(fields[4])?;
    let side = match fields[5] {
        "left" => OffsetSide::Left,
        "right" => OffsetSide::Right,
        other => return Err(format!("unknown side {other}")),
    };
    let max_deviation_mm = rational(fields[6])?;
    let max_depth = fields[7].parse::<usize>().map_err(|e| e.to_string())?;
    let controls = fields[8..]
        .iter()
        .map(|field| rational_control(field))
        .collect::<Result<Vec<_>, _>>()?;
    let source = RationalBezierSpan { degree, controls };
    let request = OffsetRequest {
        source: source.clone(),
        interval,
        side,
        distance_mm,
    };
    let row = match offset_planar_bezier(request) {
        Ok(output) => {
            let OffsetKind::Exact { certificate } = output.kind;
            let mut fields = vec![
                id.to_owned(),
                "exact".into(),
                output.spans.len().to_string(),
                format!("identity={}", certificate.identity),
            ];
            for span in output.spans {
                fields.push(format!("degree={}", span.degree));
                fields.push(format!(
                    "interval={}/{}:{}/{}",
                    span.interval[0].numerator,
                    span.interval[0].denominator,
                    span.interval[1].numerator,
                    span.interval[1].denominator
                ));
                fields.extend(
                    span.controls
                        .into_iter()
                        .map(|p| format!("{},{},{},{}", p[0], p[1], p[2], p[3])),
                );
            }
            fields.join("\t")
        }
        Err(exact_refusal) if exact_refusal_precludes_approximation(exact_refusal) => {
            format!("{id}\trefused\t{exact_refusal:?}")
        }
        Err(exact_refusal) => match approximate_planar_bezier(ApproximationRequest {
            source,
            interval,
            side,
            distance_mm,
            max_deviation_mm,
            max_depth,
        }) {
            Ok(output) => {
                let mut fields = vec![
                    id.to_owned(),
                    "approx".into(),
                    output.spans.len().to_string(),
                    format!(
                        "{}/{}",
                        output.bound_mm.numerator, output.bound_mm.denominator
                    ),
                    output.method.replace(' ', "_").replace('\t', "_"),
                ];
                for span in output.spans {
                    fields.push(format!("degree={}", span.degree));
                    fields.push(format!(
                        "interval={}/{}:{}/{}",
                        span.interval[0].numerator,
                        span.interval[0].denominator,
                        span.interval[1].numerator,
                        span.interval[1].denominator
                    ));
                    fields.push(format!(
                        "error={}/{}",
                        span.error_bound_mm.numerator, span.error_bound_mm.denominator
                    ));
                    fields.extend(
                        span.controls
                            .into_iter()
                            .map(|p| format!("{},{},{},{}", p[0], p[1], p[2], p[3])),
                    );
                }
                fields.join("\t")
            }
            Err(approx_refusal) => format!("{id}\trefused\t{exact_refusal:?}|{approx_refusal:?}"),
        },
    };
    Ok(row)
}

fn main() -> ExitCode {
    let Some(path) = env::args().nth(1) else {
        eprintln!("usage: edge_offset_oracle INPUT.tsv");
        return ExitCode::from(2);
    };
    let input = match fs::read_to_string(path) {
        Ok(text) => text,
        Err(error) => {
            eprintln!("could not read input: {error}");
            return ExitCode::from(2);
        }
    };
    for line in input.lines().filter(|line| !line.trim().is_empty()) {
        match process(line) {
            Ok(output) => println!("{output}"),
            Err(error) => {
                eprintln!("invalid input record: {error}");
                return ExitCode::from(2);
            }
        }
    }
    ExitCode::SUCCESS
}
