use solidcraft_trivariate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    nurbs_body::NurbsBody,
    section_patches::{self, edit_cap, NativeCapSelection},
};
#[path = "references/edge_generality_corpus.rs"]
mod corpus;
const SEED: u64 = 0x6e0d_2026_1204;
fn m(d: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: 1,
        denominator: d,
    }
}
fn wall(body: &NurbsBody, op: &str) -> String {
    body.boundary_regions
        .iter()
        .find(|r| r.lineage.field("operation_id").and_then(|v| v.text()).ok() == Some(op))
        .unwrap()
        .feature
        .clone()
}
#[test]
fn cap_plan_t2() {
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let body = section_patches::native_body_rings(&corpus::recipe(&spec)).unwrap();
        body.certified_spans(200000).unwrap();
        for target in 0..=usize::from(!spec.holes.is_empty()) {
            let op = if target == 0 {
                format!("{}-op", spec.id)
            } else {
                "hole0-op".into()
            };
            let feature = wall(&body, &op);
            for d in [2, 5, 0] {
                let operation = if d == 0 {
                    EdgeOperation::Chamfer {
                        setback_first_mm: m(2),
                        setback_second_mm: m(2),
                    }
                } else {
                    EdgeOperation::Fillet { radius_mm: m(d) }
                };
                let sel = NativeCapSelection {
                    wall_feature: feature.clone(),
                    upper: d != 0,
                };
                let tag = format!("{case}-{target}-{d}");
                let before = body.to_json();
                match edit_cap(&body, &sel, operation) {
                    Err(e) => {
                        // A new refusal must not be hidden by a better aggregate.
                        let known = matches!(
                            (case, target, d),
                            (6 | 11, 1, 0 | 2) | (10 | 16 | 22, 0, _) | (11, 0, 0 | 2)
                        );
                        assert!(
                            known
                                && matches!(
                                    e,
                                    "native_cap_cell_folds" | "native_cap_cell_inconclusive"
                                ),
                            "{tag}: unexpected CAD refusal {e}"
                        );
                        println!("{tag} CAD {e}");
                    }
                    Ok(edit) => {
                        let native = edit.body.to_json();
                        let plan = edit.body.certified_spans(200_000).unwrap_or_else(|e| {
                            panic!("{tag}: CAD succeeded but analysis failed: {e}")
                        });
                        assert!(!plan.is_empty());
                        assert_eq!(native, edit.body.to_json());
                        println!("{tag} OK");
                    }
                }
                assert_eq!(body.to_json(), before);
            }
        }
    }
}

#[test]
#[ignore = "manual edit-chain size diagnostic"]
fn growth() {
    let n = if std::env::var_os("SCT_LONG_CHAIN").is_some() {
        25
    } else {
        10
    };
    let recipe = chain_recipe(n);
    let mut b = section_patches::native_body_rings(&recipe).unwrap();
    for i in 0..=2 * n {
        println!(
            "step={i} parents={} controls={} bytes={}",
            b.parents.len(),
            b.parents.iter().map(|p| p.controls.len()).sum::<usize>(),
            b.to_json().to_string().len()
        );
        if i == 2 * n {
            break;
        }
        let sel = NativeCapSelection {
            wall_feature: wall(&b, &format!("h{}-op", i / 2)),
            upper: i % 2 == 0,
        };
        b = edit_cap(&b, &sel, EdgeOperation::Fillet { radius_mm: m(2) })
            .unwrap()
            .body;
    }
    b.certified_spans(200000).unwrap();
}
#[test]
#[ignore = "full native replay and Q2 stiffness assembly"]
fn cap_solve() {
    use solidcraft_trivariate::{
        json::parse,
        mechanical_job::{solve_certified_polynomial_native, SingularQuadrature},
        section_patches::NativeFeature,
    };
    for (case, hole) in [(0, false), (12, true), (12, false)] {
        let spec = corpus::spec(case, SEED);
        let mut feature = NativeFeature::new(spec.id.clone(), corpus::recipe(&spec)).unwrap();
        let contour = if hole {
            "hole0".into()
        } else {
            format!("{}-outline", spec.id)
        };
        feature
            .cap_edit(&contour, true, EdgeOperation::Fillet { radius_mm: m(2) })
            .unwrap();
        let snapshot = feature.to_json();
        assert_eq!(
            feature.body().to_json(),
            NativeFeature::from_json(&snapshot)
                .unwrap()
                .body()
                .to_json()
        );
        let mut initial = None;
        for order in [6, 10] {
            let job = parse(
                &include_str!("../docs/reviews/stock-round-pole/job.json")
                    .replace("\"order\": 16", &format!("\"order\": {order}")),
            )
            .unwrap();
            let result =
                solve_certified_polynomial_native(&snapshot, &job, SingularQuadrature::Auto, false)
                    .unwrap();
            let number = |key| result.field(key).unwrap().number::<f64>().unwrap();
            let energy = number("strain_energy_n_mm");
            println!(
                "volume={} applied={}",
                number("integrated_volume_mm3"),
                result.field("applied_force_n").unwrap()
            );
            if let Some(first) = initial {
                let ratio: f64 = energy / first;
                assert!((ratio - 1.).abs() < 0.01);
            }
            initial = Some(energy);
            if case == 0 && order == 10 {
                // Integrate nested rectangular sections at the fillet height.
                let (l, b, r) = (40. * spec.unit as f64, 20. * spec.unit as f64, 0.5_f64);
                let pi = std::f64::consts::PI;
                let volume = l * b * spec.height as f64 - 2. * (l + b) * r * r * (1. - pi / 4.)
                    + 4. * r.powi(3) * (5. / 3. - pi / 2.);
                assert!((number("integrated_volume_mm3") / volume - 1.).abs() < 1e-8);
            }
            assert!(energy > 0. && number("relative_residual") < 1e-8);
            println!(
                "{case} {contour} q{order} energy={energy} residual={} cells={} subcells={}",
                number("relative_residual"),
                number("cells"),
                number("volume_integration_subcells")
            );
        }
    }
}

#[test]
fn generated_four_wall_caps() {
    use solidcraft_trivariate::{json::parse, section_patches::edit_cap_for_analysis};
    let mut rng = corpus::Prng::new(SEED);
    for i in 0..50 {
        let scale = 1 + rng.next(4);
        let (x, y) = (rng.next(99) - 50, rng.next(119) - 60);
        let (a, b) = (scale * (6 + rng.next(31)), scale * (7 + rng.next(23)));
        let z = scale * (4 + rng.next(11));
        let vs = [[0, 0], [a, 0], [a, b], [0, b]].map(|[u, v]| match i % 4 {
            0 => [x + u, y + v],
            1 => [x - v, y + u],
            2 => [x - u, y - v],
            _ => [x + v, y - u],
        });
        let r=parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"plate","outer":{{"id":"rim","vertices":{vs:?},"entity_ids":["a","b","c","d"]}},"operations":[],"height_mm":{z}}}"#)).unwrap();
        let body = section_patches::native_body_rings(&r).unwrap();
        let before = body.to_json();
        let sel = NativeCapSelection {
            wall_feature: wall(&body, "plate"),
            upper: i % 2 == 0,
        };
        let op = EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: i128::from(scale),
                denominator: 2,
            },
        };
        let (out, plan) = edit_cap_for_analysis(&body, &sel, op, 64).unwrap();
        assert_eq!(out.body.parents.len(), body.parents.len());
        assert!(plan.iter().any(|s| matches!(
            s.class,
            solidcraft_trivariate::nurbs_body::map_class::MapClass::Sectors { .. }
        )));
        assert!(edit_cap_for_analysis(&body, &sel, op, plan.len() - 1).is_err());
        assert_eq!(body.to_json(), before);
    }
}

/// Replay the full-contour transaction when a fixed atlas cannot carry
/// the edit. Do not count the unchanged body of a refused edit as a plan.
#[test]
fn certified_repartition_after_fixed_plan_refusal() {
    use section_patches::{EditEngine, NativeFeature};
    for (case, hole) in [
        (6, true),
        (10, false),
        (11, false),
        (11, true),
        (16, false),
        (22, false),
    ] {
        let spec = corpus::spec(case, SEED);
        let contour = if hole {
            "hole0".into()
        } else {
            format!("{}-outline", spec.id)
        };
        let base = NativeFeature::new(spec.id.clone(), corpus::recipe(&spec)).unwrap();
        for d in [2, 5, 0] {
            if d == 5 && (hole || case == 11) {
                continue;
            }
            let mut f = base.clone();
            let operation = if d == 0 {
                EdgeOperation::Chamfer {
                    setback_first_mm: m(2),
                    setback_second_mm: m(2),
                }
            } else {
                EdgeOperation::Fillet { radius_mm: m(d) }
            };
            let report = f.cap_edit(&contour, d != 0, operation).unwrap();
            println!("{case}-{hole}-{d} {:?}", report.edit.engine);
            if let EditEngine::SectionRebuild { reason, .. } = report.edit.engine {
                assert!(matches!(
                    reason.as_str(),
                    "native_cap_cell_folds" | "native_cap_cell_inconclusive"
                ));
            }
            assert_ne!(base.body().to_json(), f.body().to_json());
            assert!(!f.body().certified_spans(200000).unwrap().is_empty());
            let saved = f.to_json();
            assert_eq!(
                NativeFeature::from_json(&saved).unwrap().body().to_json(),
                f.body().to_json()
            );
        }
    }
}

#[test]
fn repartition_cannot_bypass_layer_clearance() {
    use section_patches::NativeFeature;
    let spec = corpus::spec(22, SEED);
    let mut feature = NativeFeature::new(spec.id.clone(), corpus::recipe(&spec)).unwrap();
    let before = feature.to_json();
    let operation = EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: i128::from(spec.height) + 1,
            denominator: 1,
        },
    };
    assert!(feature
        .cap_edit(&format!("{}-outline", spec.id), true, operation)
        .is_err());
    assert_eq!(before, feature.to_json());
}

/// Alternate continuations alone exhaust the primary corner layout here.
/// Exercise the public transaction, not just construction of a trial plan.
#[test]
fn alternate_junction_replay() {
    use section_patches::{EditEngine, NativeFeature};
    let spec = corpus::spec(10, 0x0bad_cafe_2026);
    let mut feature = NativeFeature::new(spec.id.clone(), corpus::recipe(&spec)).unwrap();
    let contour = format!("{}-outline", spec.id);
    let report = feature
        .cap_edit(&contour, true, EdgeOperation::Fillet { radius_mm: m(2) })
        .unwrap();
    assert!(matches!(
        report.edit.engine,
        EditEngine::SectionRebuild {
            on_base_plan: false,
            ..
        }
    ));
    let snapshot = feature.to_json();
    let loaded = NativeFeature::from_json(&snapshot).unwrap();
    assert_eq!(loaded.body().to_json(), feature.body().to_json());
    assert!(!loaded.body().certified_spans(4096).unwrap().is_empty());
}

#[test]
fn cap_sector_replay() {
    use section_patches::{EditEngine, NativeFeature};
    for (case, target) in [(10, "gen10-outline"), (16, "hole1")] {
        let spec = corpus::spec(case, 0x41af_20cd_b975);
        let mut f = NativeFeature::new(spec.id.clone(), corpus::recipe(&spec)).unwrap();
        let report = f
            .cap_edit(target, true, EdgeOperation::Fillet { radius_mm: m(2) })
            .unwrap();
        let EditEngine::SectionRebuild { variant, .. } = report.edit.engine else {
            panic!("expected a certified partition change");
        };
        println!("case {case}: plan {variant}");
        let loaded = NativeFeature::from_json(&f.to_json()).unwrap();
        assert_eq!(loaded.body().to_json(), f.body().to_json());
        assert!(!loaded.body().certified_spans(200_000).unwrap().is_empty());
    }
}

/// Check the fixed partition before any search can recover the edit.
#[test]
fn thin_cap_folds_are_refuted() {
    for (seed, case, hole, denominator) in [
        (0x1234_5678_9abc, 12, Some(0), 2),
        (0x1234_5678_9abc, 12, Some(0), 1),
        (0x9a7b_36c8_ed04, 18, Some(0), 2),
        (0x9a7b_36c8_ed04, 18, Some(0), 1),
        (0x41af_20cd_b975, 16, None, 2),
        (0x41af_20cd_b975, 16, Some(1), 2),
        (0x41af_20cd_b975, 18, Some(0), 2),
        (0x0bad_cafe_2026, 20, Some(0), 1),
        (0x0bad_cafe_2026, 21, Some(0), 2),
    ] {
        let spec = corpus::spec(case, seed);
        let body = section_patches::native_body_rings(&corpus::recipe(&spec)).unwrap();
        let op = hole.map_or_else(|| format!("{}-op", spec.id), |k| format!("hole{k}-op"));
        let pick = NativeCapSelection {
            wall_feature: wall(&body, &op),
            upper: true,
        };
        let res = edit_cap(
            &body,
            &pick,
            EdgeOperation::Fillet {
                radius_mm: m(denominator),
            },
        );
        assert_eq!(
            res.err(),
            Some("native_cap_cell_folds"),
            "{seed:x}/{} {op}",
            spec.id
        );
    }
}

fn chain_recipe(n: usize) -> solidcraft_trivariate::json::Json {
    use solidcraft_trivariate::json::parse;
    let width = 12 * n + 2;
    let holes = (0..n)
        .map(|i| {
            let a = 4 + 12 * i;
            let b = a + 6;
            parse(&format!(
                r#"{{
            "id":"h{i}", "operation_id":"h{i}-op", "operation":"remove",
            "z_interval_mm":[0,10], "vertices":[[{a},4],[{b},4],[{b},10],[{a},10]],
            "entity_ids":["a{i}","b{i}","c{i}","d{i}"]
        }}"#
            ))
            .unwrap()
        })
        .collect();
    let ops = solidcraft_trivariate::json::Json::Array(holes);
    let recipe = parse(&format!(
        r#"{{
        "family":"sketch_layers_v2","base_operation_id":"plate",
        "outer":{{"id":"rim","vertices":[[0,0],[{width},0],[{width},14],[0,14]],
            "entity_ids":["a","b","c","d"]}},
        "operations":{ops},"height_mm":10
    }}"#
    ))
    .unwrap();
    recipe
}

#[test]
#[ignore = "desktop-scale history replay diagnostic"]
fn history_prefix_cost() {
    use section_patches::NativeFeature;
    use std::time::Instant;
    let mut f = NativeFeature::new("plate".into(), chain_recipe(25)).unwrap();
    let op = |d| EdgeOperation::Fillet { radius_mm: m(d) };
    for i in 0..50 {
        let id = format!("h{}", i / 2);
        f.cap_edit(&id, i % 2 == 0, op(2)).unwrap();
        if ![10, 20, 50].contains(&(i + 1)) {
            continue;
        }
        let now = Instant::now();
        let mut branch = f.clone();
        let fork = now.elapsed();
        let now = Instant::now();
        branch.cap_edit(&id, false, op(3)).unwrap();
        let warm = now.elapsed();
        let mut restored = NativeFeature::from_json(&f.to_json()).unwrap();
        let now = Instant::now();
        restored.cap_edit(&id, false, op(3)).unwrap();
        let cold = now.elapsed();
        assert_eq!(restored.to_json(), branch.to_json());
        let now = Instant::now();
        restored.cap_edit(&id, false, op(2)).unwrap();
        let repeat = now.elapsed();
        assert_eq!(restored.to_json(), f.to_json());
        println!(
            "edits={} fork={fork:?} warm={warm:?} cold={cold:?} repeat={repeat:?}",
            i + 1
        );
    }
}
