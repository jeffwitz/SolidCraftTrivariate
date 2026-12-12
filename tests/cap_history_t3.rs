use solidcraft_trivariate::{
    edge_ops::{EdgeOperation as Op, RationalMeasure},
    section_patches::NativeFeature,
};
use std::collections::BTreeMap;
#[path = "references/edge_generality_corpus.rs"]
mod corpus;

fn m(d: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: 1,
        denominator: d,
    }
}

fn sweep(seed: u64) -> Vec<(String, String, bool)> {
    let mut rows = vec![];
    for i in 0..24 {
        let spec = corpus::spec(i, seed);
        let id = format!("{seed:x}/{}", spec.id);
        let base = match NativeFeature::new(spec.id.clone(), corpus::recipe(&spec)) {
            Ok(f) => f,
            Err(e) => {
                println!("FAIL {id} {e}");
                rows.push((id, "build".into(), false));
                continue;
            }
        };
        rows.push((id.clone(), "build".into(), true));
        let mut targets = vec![(
            format!("{}-outline", spec.id),
            format!("outer/{:?}", spec.outline),
        )];
        for (k, h) in spec.holes.iter().enumerate() {
            if k == 0 || k + 1 == spec.holes.len() {
                targets.push((format!("hole{k}"), format!("hole/{h:?}")));
            }
        }
        for (c, family) in targets {
            for (name, op, upper) in [
                ("F05", Op::Fillet { radius_mm: m(2) }, true),
                ("F1", Op::Fillet { radius_mm: m(1) }, true),
                (
                    "C05",
                    Op::Chamfer {
                        setback_first_mm: m(2),
                        setback_second_mm: m(2),
                    },
                    false,
                ),
                (
                    "C03",
                    Op::Chamfer {
                        setback_first_mm: m(2),
                        setback_second_mm: m(3),
                    },
                    false,
                ),
            ] {
                let tag = format!("{id}/{c}/{name}");
                let mut f = base.clone();
                let ok = match f.cap_edit(&c, upper, op) {
                    Err(e) => {
                        assert_eq!(f.to_json().to_string(), base.to_json().to_string());
                        println!("FAIL {tag} {e}");
                        false
                    }
                    Ok(_) => {
                        let plan = f
                            .body()
                            .certified_spans(200000)
                            .unwrap_or_else(|e| panic!("{tag}: {e}"));
                        assert!(!plan.is_empty());
                        true
                    }
                };
                rows.push((tag, family.clone(), ok));
            }
        }
    }
    rows
}

#[test]
#[ignore = "T3, see make check-cap-history"]
fn heldout() {
    let custom = std::env::var_os("SEEDS").is_some();
    let seeds = std::env::var("SEEDS").unwrap_or_else(|_| {
        "123456789abc,0badcafe2026,52c94d83a107,9a7b36c8ed04,ea8127b64950,41af20cdb975".into()
    });
    let mut counts = BTreeMap::new();
    let handles: Vec<_> = seeds
        .split(',')
        .map(|s| {
            let seed = u64::from_str_radix(&s.trim().trim_start_matches("0x").replace('_', ""), 16)
                .unwrap();
            std::thread::spawn(move || sweep(seed))
        })
        .collect();
    let mut regressions = vec![];
    let allowed = include_str!("references/cap_history_t3_refusals.txt")
        .lines()
        .collect::<std::collections::BTreeSet<_>>();
    for (index, h) in handles.into_iter().enumerate() {
        let cohort = if custom {
            "custom"
        } else if index < 2 {
            "replication"
        } else {
            "heldout"
        };
        for (tag, family, ok) in h.join().unwrap() {
            if !ok && !custom && !allowed.contains(tag.as_str()) {
                regressions.push(tag);
            }
            let pair = counts.entry(format!("{cohort} {family}")).or_insert((0, 0));
            pair.0 += usize::from(ok);
            pair.1 += 1;
        }
    }
    for (family, (ok, n)) in counts {
        println!("{family} {ok}/{n} {:.2}%", 100. * ok as f64 / n as f64);
    }
    assert!(regressions.is_empty(), "New refusals: {regressions:?}");
}

#[test]
#[ignore = "T3 repeated edits"]
fn replace_same_contour() {
    let s = corpus::spec(0, 0x52c94d83a107);
    let c = format!("{}-outline", s.id);
    let base = NativeFeature::new(s.id.clone(), corpus::recipe(&s)).unwrap();
    let mut f = base.clone();
    let mut sizes = [0; 2];
    for i in 0..50 {
        let k = i % 2;
        sizes[k] = 2 + (i / 2) % 4;
        f.cap_edit(
            &c,
            k == 0,
            Op::Fillet {
                radius_mm: m(sizes[k] as i128),
            },
        )
        .unwrap();
        let mut direct = base.clone();
        for (j, &size) in sizes.iter().enumerate() {
            if size > 0 {
                direct
                    .cap_edit(
                        &c,
                        j == 0,
                        Op::Fillet {
                            radius_mm: m(size as i128),
                        },
                    )
                    .unwrap();
            }
        }
        assert_eq!(f.to_json(), direct.to_json());
        assert_eq!(f.edits().len(), (i + 1).min(2));
        let count = f
            .body()
            .parents
            .iter()
            .map(|p| p.controls.len())
            .sum::<usize>();
        println!(
            "step={} edits={} controls={count} bytes={}",
            i + 1,
            f.edits().len(),
            f.to_json().to_string().len()
        );
    }
}

#[test]
#[ignore = "T3 mechanical history"]
fn semantic_caps_after_rebuild() {
    use solidcraft_trivariate::{
        json::parse,
        mechanical_job::{solve_certified_polynomial_native, SingularQuadrature},
        section_patches::PartitionChange,
    };
    let s = corpus::spec(22, 0x6e0d_2026_1204);
    let mut f = NativeFeature::new(s.id.clone(), corpus::recipe(&s)).unwrap();
    let job = parse(
        &include_str!("../docs/reviews/stock-round-pole/job.json")
            .replace("\"order\": 16", "\"order\": 8"),
    )
    .unwrap();
    let area = 972. - 36. - 18. * std::f64::consts::PI;
    for inset in [0., 0.5] {
        if inset > 0. {
            let report = f
                .cap_edit(
                    &format!("{}-outline", s.id),
                    true,
                    Op::Fillet { radius_mm: m(2) },
                )
                .unwrap();
            assert!(matches!(
                report.edit.partition_change,
                PartitionChange::Repartitioned
            ));
        }
        let solution =
            solve_certified_polynomial_native(&f.to_json(), &job, SingularQuadrature::Auto, false)
                .unwrap();
        // Offset the rectilinear exterior only. Hole boundaries are unchanged.
        let expected = area - 176. * inset + 4. * inset * inset;
        for (field, sign) in [("applied_force_n", -1.), ("reaction_force_n", 1.)] {
            let z = solution.field(field).unwrap().items().unwrap()[2]
                .number::<f64>()
                .unwrap();
            println!("{field} {z} expected {}", sign * expected);
            assert!((z / expected - sign).abs() < 1e-6);
        }
    }
}
