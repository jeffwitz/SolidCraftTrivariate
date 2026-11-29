//! Test-only public-API runner for the independent planar NURBS corpus.
//! This is deliberately a small JSON adapter, not a production interchange format.

use solidcraft_trivariate::edge_ops::offset::OffsetSide;
use solidcraft_trivariate::edge_ops::offset_nurbs::{
    offset_planar_nurbs, NurbsOffsetRequest, NurbsSpanKind,
};
use solidcraft_trivariate::edge_ops::RationalMeasure;
use solidcraft_trivariate::json::{parse, Json};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::process;

fn field<'a>(j: &'a Json, name: &str) -> &'a Json {
    j.field(name).unwrap_or_else(|e| fail(e))
}

fn fail(message: &str) -> ! {
    eprintln!("nurbs offset oracle runner: {message}");
    process::exit(2)
}

fn integer(j: &Json) -> i64 {
    j.number().unwrap_or_else(|e| fail(e))
}

fn text(j: &Json) -> String {
    j.text().unwrap_or_else(|e| fail(e)).to_owned()
}

fn rational(s: &str) -> RationalMeasure {
    let (n, d) = s.split_once('/').unwrap_or((s, "1"));
    RationalMeasure {
        numerator: n
            .parse()
            .unwrap_or_else(|_| fail("invalid rational numerator")),
        denominator: d
            .parse()
            .unwrap_or_else(|_| fail("invalid rational denominator")),
    }
}

fn num(n: impl ToString) -> Json {
    Json::Number(n.to_string())
}
fn strj(s: impl Into<String>) -> Json {
    Json::String(s.into())
}
fn arr(values: impl IntoIterator<Item = Json>) -> Json {
    Json::Array(values.into_iter().collect())
}
fn pair_i64(v: [i64; 2]) -> Json {
    arr(v.into_iter().map(num))
}
fn pair_q(v: [RationalMeasure; 2]) -> Json {
    arr(v
        .into_iter()
        .map(|q| arr([num(q.numerator), num(q.denominator)])))
}

fn run_case(case: &Json) -> Json {
    let source_id = text(field(case, "source_id"));
    let degree: usize = field(case, "degree").number().unwrap_or_else(|e| fail(e));
    let knots = field(case, "knots")
        .items()
        .unwrap_or_else(|e| fail(e))
        .iter()
        .map(integer)
        .collect::<Vec<_>>();
    let controls = field(case, "controls")
        .items()
        .unwrap_or_else(|e| fail(e))
        .iter()
        .map(|row| {
            let values = row.items().unwrap_or_else(|e| fail(e));
            if values.len() != 3 {
                fail("expected homogeneous planar control [xw,yw,w]");
            }
            [
                integer(&values[0]),
                integer(&values[1]),
                integer(&values[2]),
            ]
        })
        .collect::<Vec<_>>();
    let side = match text(field(case, "side")).as_str() {
        "left" => OffsetSide::Left,
        "right" => OffsetSide::Right,
        _ => fail("unknown offset side"),
    };
    let max_deviation_mm = rational(&text(field(case, "max_deviation_mm")));
    let max_depth: usize = field(case, "max_depth")
        .number()
        .unwrap_or_else(|e| fail(e));
    let request = NurbsOffsetRequest {
        source_id: source_id.clone(),
        degree,
        knots: knots.clone(),
        controls: controls.clone(),
        side,
        distance_mm: rational(&text(field(case, "offset_mm"))),
        max_deviation_mm: Some(max_deviation_mm),
        max_depth,
    };
    let mut row = BTreeMap::new();
    row.insert("source_id".into(), strj(source_id.clone()));
    row.insert("degree".into(), num(degree));
    row.insert("knots".into(), arr(knots.into_iter().map(num)));
    row.insert(
        "controls".into(),
        arr(controls.into_iter().map(|p| arr(p.into_iter().map(num)))),
    );
    match offset_planar_nurbs(request) {
        Err(reason) => {
            row.insert("status".into(), strj("refused"));
            row.insert("refusal".into(), strj(format!("{reason:?}")));
            row.insert("spans".into(), arr([]));
        }
        Ok(output) => {
            if output.source_id != source_id {
                fail("native source identity changed");
            }
            row.insert("status".into(), strj("accepted"));
            row.insert(
                "join_continuity".into(),
                strj(format!("{:?}", output.join_continuity)),
            );
            row.insert(
                "spans".into(),
                arr(output.spans.into_iter().map(|source_span| {
                    let (kind, bound) = match &source_span.kind {
                        NurbsSpanKind::Exact { certificate } => {
                            ("exact", Some(certificate.bound_mm))
                        }
                        NurbsSpanKind::CertifiedApproximation { bound_mm, .. } => {
                            ("approx", Some(*bound_mm))
                        }
                    };
                    let mut span = BTreeMap::new();
                    span.insert(
                        "source_span_index".into(),
                        num(source_span.source_span_index),
                    );
                    span.insert(
                        "source_interval".into(),
                        pair_i64(source_span.source_interval),
                    );
                    span.insert("kind".into(), strj(kind));
                    span.insert(
                        "bound_mm".into(),
                        bound
                            .map(|q| arr([num(q.numerator), num(q.denominator)]))
                            .unwrap_or(Json::Null),
                    );
                    span.insert(
                        "span_error_bounds_mm".into(),
                        arr(source_span.span_error_bounds_mm.into_iter().map(|v| {
                            v.map(|q| arr([num(q.numerator), num(q.denominator)]))
                                .unwrap_or(Json::Null)
                        })),
                    );
                    span.insert(
                        "offset_spans".into(),
                        arr(source_span.offset_spans.into_iter().map(|offset| {
                            let mut item = BTreeMap::new();
                            item.insert("degree".into(), num(offset.degree));
                            item.insert("interval".into(), pair_q(offset.interval));
                            item.insert(
                                "controls".into(),
                                arr(offset
                                    .controls
                                    .into_iter()
                                    .map(|p| arr(p.into_iter().map(num)))),
                            );
                            Json::Object(item)
                        })),
                    );
                    Json::Object(span)
                })),
            );
        }
    }
    Json::Object(row)
}

fn main() {
    let mut args = env::args().skip(1);
    let input = args
        .next()
        .unwrap_or_else(|| fail("usage: nurbs_offset_oracle INPUT.json OUTPUT.json"));
    let output = args
        .next()
        .unwrap_or_else(|| fail("usage: nurbs_offset_oracle INPUT.json OUTPUT.json"));
    if args.next().is_some() {
        fail("unexpected argument");
    }
    let source = fs::read_to_string(input).unwrap_or_else(|e| fail(&e.to_string()));
    let payload = parse(&source).unwrap_or_else(|e| fail(e));
    let cases = field(&payload, "cases").items().unwrap_or_else(|e| fail(e));
    let invalid = field(&payload, "invalid_cases")
        .items()
        .unwrap_or_else(|e| fail(e));
    let results = cases
        .iter()
        .chain(invalid)
        .map(run_case)
        .collect::<Vec<_>>();
    let mut report = BTreeMap::new();
    report.insert("schema".into(), strj("planar-nurbs-offset-native-v1"));
    report.insert("case_count".into(), num(results.len()));
    report.insert("results".into(), Json::Array(results));
    fs::write(output, format!("{}\n", Json::Object(report)))
        .unwrap_or_else(|e| fail(&e.to_string()));
}
