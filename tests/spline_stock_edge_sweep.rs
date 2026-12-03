//! Public transactions on generated spline-apertured stock. The explicit
//! lower bounds on accepted requests make a campaign of refusals fail.
#[path = "support/generated_spline_stock.rs"]
mod generated;
#[path = "references/multiblock_volume.rs"]
mod multiblock_volume;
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
        EdgeTreatmentOutcome::Accepted { model, report } => {
            assert!(
                model.field("body").is_ok(),
                "missing persistent NURBS parents: {context}"
            );
            (model, report)
        }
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

fn stock_widths(source: &Json) -> [f64; 2] {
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
    [delta(1, 0, 0), delta(2, 1, 1)]
}

fn sweep(seed: u64, ticks: &[i128], complete: bool) {
    let source =
        stock(seed, false).unwrap_or_else(|e| panic!("seed {seed}: source construction: {e}"));
    let parents = ids(&source);
    let [width, height] = stock_widths(&source);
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
    let mut rounded_for_refusal = None;
    // All listed sizes are inside the design envelope of every generated stock.
    // Requiring each one enforces monotonic acceptance on the sampled interval.
    for &t in ticks {
        let (rounded, _) = run(&source, upper(), fillet(t), "upper curved fillet", t);
        rounded_for_refusal = Some(rounded.clone());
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
    let rounded_for_refusal = rounded_for_refusal.unwrap();
    let too_large = request(&rounded_for_refusal, upper(), fillet(1024));
    let mut analysis = request(&final_model, upper(), fillet(1));
    analysis.regularity = RegularityMode::Analysis;
    for (req, expected, original) in [
        (
            too_large,
            RefusalCode::SizeExceedsLocalLimit,
            &rounded_for_refusal,
        ),
        (analysis, RefusalCode::AnalysisModeUnavailable, &final_model),
    ] {
        match treat_edges(req) {
            EdgeTreatmentOutcome::Refused {
                previous_model,
                code,
                ..
            } => {
                assert_eq!(code, expected, "seed {seed}: near miss");
                assert_eq!(
                    &previous_model, original,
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
    let failures = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for worker in 0..workers {
            let failures = &failures;
            scope.spawn(move || {
                for seed in (worker..50).step_by(workers) {
                    if std::panic::catch_unwind(|| sweep(seed as u64, &[1, 2, 4], true)).is_err() {
                        failures.lock().unwrap().push(seed);
                    } else {
                        eprintln!("qualified spline stock seed {seed}");
                    }
                }
            });
        }
    });
    let mut failures = failures.into_inner().unwrap();
    failures.sort_unstable();
    assert!(
        failures.is_empty(),
        "failed spline stock seeds {failures:?}"
    );
}

fn complementary(seed: u64, straight_fillet: bool) {
    let source = stock(seed, false).unwrap();
    let parents = ids(&source);
    let mut model = source;
    let mut operations = vec![("upper spline chamfer", "cap_end", lip(), chamfer(2))];
    if straight_fillet {
        operations.extend([
            ("lower spline fillet", "cap_start", lip(), fillet(2)),
            (
                "exterior straight fillet",
                "cap_start",
                wall("south"),
                fillet(4),
            ),
        ]);
    } else {
        operations.push(("lower spline chamfer", "cap_start", lip(), chamfer(2)));
    }
    operations.extend([
        (
            "larger first chamfer",
            "cap_start",
            wall("south"),
            chamfer(4),
        ),
        (
            "smaller second chamfer",
            "cap_start",
            wall("east"),
            chamfer(2),
        ),
    ]);
    for (stage, cap_role, side, op) in operations {
        (model, _) = success(
            &model,
            edge(cap(cap_role), side),
            op,
            &format!("seed {seed}: {stage}"),
        );
        assert_eq!(ids(&model), parents, "seed {seed}: {stage}");
    }
    assert_eq!(
        audit_operand(&model).unwrap(),
        NurbsBody::from_json(model.field("body").unwrap()).unwrap()
    );
}

#[test]
#[ignore = "T3: reverse lip operations and earlier larger adjacent chamfer"]
fn spline_stock_edge_sweep_complementary() {
    for seed in [0, 1, 2] {
        complementary(seed, true);
    }
}

#[test]
#[ignore = "T3: larger first setback on two adjacent stock walls"]
fn spline_stock_edge_sweep_reverse_setbacks() {
    for seed in [0, 1, 2] {
        complementary(seed, false);
    }
}

#[test]
#[ignore = "T3: first treatment on exterior stock before either aperture lip"]
fn spline_stock_edge_sweep_first_exterior() {
    for seed in [0, 1, 2] {
        let source = stock(seed, false).unwrap();
        let parents = ids(&source);
        for id in ["south", "east"] {
            for op in [fillet(2), chamfer(2)] {
                let (model, _) = success(
                    &source,
                    edge(cap("cap_start"), wall(id)),
                    op.clone(),
                    &format!("seed {seed}: first exterior {id} {op:?}"),
                );
                assert_eq!(ids(&model), parents);
                assert_eq!(
                    audit_operand(&model).unwrap(),
                    NurbsBody::from_json(model.field("body").unwrap()).unwrap()
                );
            }
        }
    }
}

// The contact offset on the eight-span C1 aperture requires additional
// internal parameter intervals at the larger of these two requested radii.
#[test]
fn reentrant_aperture_refines_the_offset_without_changing_parents() {
    let source = scalloped_stock(0).expect("scalloped native stock");
    for t in [1, 2] {
        let (model, _) = success(
            &source,
            edge(cap("cap_end"), lip()),
            fillet(t),
            &format!("scalloped upper rim {t}/4 mm"),
        );
        assert_eq!(ids(&model), ids(&source));
    }
}

#[test]
#[ignore = "focused replay of a generated T3 initial mixed Bernstein enclosure"]
fn generated_mixed_jacobian_enclosure_at_adjacent_stock_chamfers() {
    for seed in [22, 34] {
        sweep(seed, &[4], true);
    }
}

#[test]
fn through_cut_preserves_the_two_persistent_cap_records() {
    let stock = opposing_cap_stock(0).expect("two mitred caps and spline through-cut");
    let history = stock.field("solidcraft_operand").unwrap();
    let records = history.field("operations").unwrap().items().unwrap();
    assert_eq!(records.len(), 3);
    for (record, role) in records[..2].iter().zip(["cap_end", "cap_start"]) {
        let selection = record.field("selection").unwrap();
        assert_eq!(
            selection.field("kind").unwrap().text().unwrap(),
            "outer_cap_edges"
        );
        assert_eq!(
            selection.field("design_face").unwrap().text().unwrap(),
            cap(role)
        );
    }
    assert_eq!(
        records[2].field("engine").unwrap().text().unwrap(),
        "face_profile_extrusion_v1"
    );
    let geometry = solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&stock)
        .expect("exact replay of both caps and cut from sharp stock");
    assert_eq!(
        geometry.field("blocks").unwrap(),
        stock.field("blocks").unwrap()
    );
    let upper_only = generated::stock(0, false).unwrap();
    let [w, h] = stock_widths(&upper_only);
    let s = records[1]
        .field("operation")
        .unwrap()
        .field("sizes_mm")
        .unwrap()
        .items()
        .unwrap()[0]
        .items()
        .unwrap();
    let d = s[0].number::<f64>().unwrap() / s[1].number::<f64>().unwrap();
    // At depth z in the bottom bevel the section loses an exterior strip of
    // area 2(w+h)z - 4z²; the common through-hole cancels in the comparison.
    let expected = (w + h) * d * d - 4.0 * d * d * d / 3.0;
    let (a, ja) = multiblock_volume::integrate(&upper_only, 16);
    let (b, jb) = multiblock_volume::integrate(&stock, 16);
    assert!(ja > 0. && jb > 0.);
    assert!(
        ((a - b) - expected).abs() < 2e-8,
        "bottom bevel loss {}, expected {expected}",
        a - b
    );
    let partial = single_opposite_cap_stock(0).expect("native single-wall bevel then through-cut");
    let single = solidcraft_trivariate::edge_treatment_complex::audited_operand_geometry(&partial)
        .expect("exact replay of the full perimeter, single edge and opening");
    let chain = partial
        .field("solidcraft_operand")
        .unwrap()
        .field("operations")
        .unwrap()
        .items()
        .unwrap();
    assert_eq!(chain.len(), 3);
    assert_eq!(
        chain[1]
            .field("selection")
            .unwrap()
            .field("kind")
            .unwrap()
            .text()
            .unwrap(),
        "edge"
    );
    let (partial_volume, jac) = multiblock_volume::integrate(&single, 16);
    assert!(jac > 0.);
    assert!(
        ((a - partial_volume) - w * d * d / 2.).abs() < 2e-8,
        "one-wall bevel changes the wrong amount of material"
    );
}
