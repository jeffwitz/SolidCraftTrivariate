//! Public transactions on generated spline-apertured stock. The explicit
//! lower bounds on accepted requests make a campaign of refusals fail.
#[path = "support/generated_spline_stock.rs"]
mod generated;
use generated::*;
use solidcraft_trivariate::{
    edge_ops::*, embedded_edge_edit::audit_operand, json::Json, nurbs_body::NurbsBody,
};
use std::collections::BTreeSet;

fn success(
    operand: &Json,
    target: SelectionTarget,
    op: EdgeOperation,
    context: &str,
) -> (Json, ConstructionReport) {
    match treat_edges(request(operand, target, op)) {
        EdgeTreatmentOutcome::Accepted { model, report } => (model, report),
        EdgeTreatmentOutcome::Refused {
            previous_model,
            code,
            details,
        } => {
            assert_eq!(previous_model, *operand, "mutation on refusal: {context}");
            panic!("{context}: {code:?} {details:?}");
        }
    }
}

fn fillet(ticks: i128) -> EdgeOperation {
    EdgeOperation::Fillet {
        radius_mm: mm(ticks, 4),
    }
}
fn chamfer(ticks: i128) -> EdgeOperation {
    EdgeOperation::Chamfer {
        setback_first_mm: mm(ticks, 4),
        setback_second_mm: mm(ticks, 4),
    }
}
fn ids(model: &Json) -> BTreeSet<String> {
    if let Ok(body) = model.field("body") {
        NurbsBody::from_json(body)
            .unwrap()
            .parents
            .into_iter()
            .map(|p| p.id)
            .collect()
    } else {
        model
            .field("blocks")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|b| b.field("id").unwrap().text().unwrap().to_owned())
            .collect()
    }
}

fn check_loss(report: &ConstructionReport, expected: f64, seed: u64) {
    assert_eq!(report.chains.len(), 1);
    let chain = &report.chains[0];
    let real = |r: RationalMeasure| r.numerator as f64 / r.denominator as f64;
    let actual = -real(chain.signed_volume_change_mm3);
    let bound = chain.signed_volume_error_bound_mm3.map(real).unwrap_or(0.);
    assert!(
        (actual - expected).abs() <= bound + 1e-10,
        "seed {seed}: material loss {actual}, oracle {expected} ± {bound}"
    );
}

fn sweep(seed: u64, ticks: &[i128], complete: bool) {
    let source =
        stock(seed, false).unwrap_or_else(|e| panic!("seed {seed}: source construction: {e}"));
    let parents = ids(&source);
    let vertices = source
        .field("solidcraft_operand")
        .unwrap()
        .field("root_model")
        .unwrap()
        .field("outer")
        .unwrap()
        .field("vertices")
        .unwrap()
        .items()
        .unwrap();
    let delta = |i: usize, j: usize, axis: usize| {
        (vertices[i].items().unwrap()[axis].number::<f64>().unwrap()
            - vertices[j].items().unwrap()[axis].number::<f64>().unwrap())
        .abs()
    };
    let width = delta(1, 0, 0);
    let height = delta(2, 1, 1);
    let upper = || edge(cap("cap_end"), lip());
    let lower = || edge(cap("cap_start"), lip());
    let south = || edge(cap("cap_start"), wall("south"));
    let east = || edge(cap("cap_start"), wall("east"));
    let run = |m: &Json, target, operation, stage: &str, t: i128| {
        let context = format!("seed {seed}, {stage}, {t}/4 mm");
        let (next, report) = success(m, target, operation, &context);
        assert_eq!(ids(&next), parents, "parents changed: {context}");
        (next, report)
    };
    let mut last = None;
    // All listed sizes are inside the design envelope of every generated stock.
    // Requiring each one enforces monotonic acceptance on the sampled interval.
    for &t in ticks {
        let (rounded, _) = run(&source, upper(), fillet(t), "upper curved fillet", t);
        // T2 samples the second fillet size independently and runs one complete
        // four-operation history. T3 repeats that complete history at each size.
        if !complete && Some(&t) != ticks.last() {
            continue;
        }
        let (rimmed, _) = run(&rounded, lower(), chamfer(t), "lower curved chamfer", t);
        let (first, south_report) = run(&rimmed, south(), chamfer(t), "first planar chamfer", t);
        let (next, east_report) = run(
            &first,
            east(),
            chamfer(2 * t),
            "adjacent unequal chamfer",
            2 * t,
        );
        let d = t as f64 / 4.;
        let e = 2. * d;
        // Intersect the two independently defined right-triangular prisms.
        // At height z their overlap has area (d-z)(e-z), 0 <= z <= d.
        let overlap = d * d * e - (d + e) * d * d / 2. + d * d * d / 3.;
        check_loss(&south_report, d * d * width / 2., seed);
        check_loss(&east_report, e * e * height / 2. - overlap, seed);
        last = Some(next);
    }
    let final_model = last.unwrap();
    let replayed =
        audit_operand(&final_model).unwrap_or_else(|e| panic!("seed {seed}: history replay {e:?}"));
    assert_eq!(
        replayed,
        NurbsBody::from_json(final_model.field("body").unwrap()).unwrap()
    );
    assert_eq!(
        final_model
            .field("operations")
            .unwrap()
            .items()
            .unwrap()
            .len(),
        4
    );
    // Vary the size only, preserving the selected design identity on replacement.
    let too_large = request(&final_model, upper(), fillet(1024));
    let mut analysis = request(&final_model, upper(), fillet(1));
    analysis.regularity = RegularityMode::Analysis;
    for (req, expected) in [
        (too_large, RefusalCode::SizeExceedsLocalLimit),
        (analysis, RefusalCode::AnalysisModeUnavailable),
    ] {
        match treat_edges(req) {
            EdgeTreatmentOutcome::Refused {
                previous_model,
                code,
                ..
            } => {
                assert_eq!(code, expected, "seed {seed}: near miss");
                assert_eq!(
                    previous_model, final_model,
                    "seed {seed}: refused request changed the operand"
                );
            }
            EdgeTreatmentOutcome::Accepted { .. } => {
                panic!("seed {seed}: near miss accepted ({expected:?})")
            }
        }
    }
}

#[test]
fn spline_stock_edge_sweep_t2() {
    sweep(0, &[1, 2], false);
}

#[test]
#[ignore = "T3: complete generated aperture/stock geometry and replay"]
fn spline_stock_edge_sweep_full() {
    // Keep the exhaustive campaign bounded on shared workstations.
    let workers = std::thread::available_parallelism()
        .map_or(1, usize::from)
        .min(4);
    std::thread::scope(|scope| {
        for worker in 0..workers {
            scope.spawn(move || {
                for seed in (worker..50).step_by(workers) {
                    sweep(seed as u64, &[1, 2, 4], true);
                    eprintln!("qualified spline stock seed {seed}");
                }
            });
        }
    });
}
