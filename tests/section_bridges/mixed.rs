//! A skew convex neighbor must not suppress a rectilinear extension.
use super::*;
use std::collections::BTreeSet;

fn assert_walls(s: &Selected, stock: &Shape, holes: &[Shape]) {
    let mut walls = BTreeSet::new();
    for r in &s.refined.body.boundary_regions {
        if r.region.axis == 2 {
            continue;
        }
        let owner = r.lineage.field("sketch_entity_id").unwrap().text().unwrap();
        let role = if owner.starts_with("loop0-") {
            "lateral"
        } else {
            "through_wall"
        };
        assert_eq!(r.lineage.field("role").unwrap().text(), Ok(role));
        walls.insert(owner.to_owned());
    }
    let expected = std::iter::once(stock)
        .chain(holes)
        .enumerate()
        .flat_map(|(i, p)| (0..p.len()).map(move |j| format!("loop{i}-e{j}")))
        .collect::<BTreeSet<_>>();
    assert_eq!(walls, expected);
}

#[test]
fn fifty_mixed_chambers_and_similarities() {
    let mut state = 0x4996_0e73_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 34) % 7) as i64
    };
    let mut cases = Vec::new();
    let mut seen = BTreeSet::new();
    while seen.len() < 50 {
        let (x, y, w, h, t) = (
            24 + next(),
            24 + next(),
            36 + next(),
            38 + next(),
            10 + next(),
        );
        let mut elbow = vec![[x, y], [x + w, y]];
        if seen.len() % 2 == 0 {
            elbow.extend([[x + w, y + h], [x + w - t, y + h], [x + w - t, y + t]]);
        } else {
            elbow.push([x + w, y + t]);
        }
        elbow.extend([[x + t, y + t], [x + t, y + h], [x, y + h]]);
        let skew = vec![
            [112 + next(), 26 + next()],
            [150 + next(), 38 + next()],
            [137 + next(), 79 + next()],
            [107 + next(), 64 + next()],
        ];
        let mut holes = [elbow, skew];
        if seen.len() % 3 == 0 {
            holes.swap(0, 1);
        }
        cases.push((seen.len(), holes.clone()));
        assert!(seen.insert(holes));
    }
    // Keep the entire deterministic family in the short module checks.
    std::thread::scope(|scope| {
        for batch in cases.chunks(cases.len().div_ceil(4)) {
            scope.spawn(move || {
                for (i, holes) in batch {
                    check_motion(*i, holes);
                }
            });
        }
    });
}

fn check_motion(i: usize, holes: &[Shape]) {
    let stock = vec![[0, 0], [180, 0], [180, 110], [0, 110]];
    let mut first = None;
    for motion in [ID, [3, 4, 5, -143, 109]] {
        let mut j = recipe(&stock, holes, 22, motion);
        let s = plan_with_bridges(&j).unwrap();
        let trials = s
            .trials
            .iter()
            .filter(|t| t.source == Proposal::Extension)
            .collect::<Vec<_>>();
        assert_eq!(trials.len(), 2, "{holes:?}");
        assert!(
            trials
                .iter()
                .any(|t| t.result.as_ref().is_ok_and(|r| r.level != Level::C)),
            "{:?}",
            trials
        );
        assert_walls(&s, &stock, holes);
        let mark = (score(&s), s.winner);
        if let Some(prev) = first {
            assert_eq!(mark, prev);
        }
        first = Some(mark);
        reindex(&mut j, 1 + (i + 1) % 3, true);
        assert_identical_search(&s, plan_with_bridges(&j).unwrap());
    }
}

#[test]
fn no_axis_snapping_or_contact_with_a_skew_neighbor() {
    let stock = vec![[0, 0], [180, 0], [180, 110], [0, 110]];
    for motion in [ID, [3, 4, 5, -81, 109]] {
        let mut holes = [
            vec![[24, 24], [63, 24], [63, 35], [35, 35], [35, 62], [25, 62]],
            vec![[112, 28], [151, 40], [136, 76], [111, 64]],
        ];
        let skew = recipe(&stock, &holes, 22, motion);
        let trials = match plan_with_bridges(&skew) {
            Ok(s) => s.trials,
            Err(Refusal::NoPlan { trials, .. }) => trials,
            Err(e) => panic!("unexpected: {e:?}"),
        };
        assert!(trials.iter().all(|t| t.source != Proposal::Extension));
        holes[0][5][0] = 24;
        holes[1][0] = [63, 30];
        let touch = recipe(&stock, &holes, 22, motion);
        let saved = touch.clone();
        assert!(plan_with_bridges(&touch).is_err());
        assert_eq!(saved, touch);
    }
}

// A triangle and a skew quadrilateral among reentrant openings. Neither
// design had a closed plan before the independent chamber proposals.
#[test]
fn mixed_neighbors_survive_step_and_a_locked_round_trip() {
    use solidcraft_trivariate::section_patches::NativeFeature;
    let stock = vec![[0, 0], [200, 0], [200, 140], [0, 140]];
    for (height, holes) in [
        (
            21,
            vec![
                vec![
                    [149, 101],
                    [149, 133],
                    [142, 133],
                    [142, 108],
                    [129, 108],
                    [129, 101],
                ],
                vec![
                    [28, 106],
                    [10, 106],
                    [10, 86],
                    [14, 86],
                    [14, 102],
                    [24, 102],
                    [24, 86],
                    [28, 86],
                ],
                vec![[163, 33], [174, 13], [179, 35]],
            ],
        ),
        (
            20,
            vec![
                vec![[24, 22], [40, 10], [45, 32], [28, 33]],
                vec![[92, 42], [76, 42], [76, 37], [87, 37], [87, 30], [92, 30]],
            ],
        ),
    ] {
        let mut previous = None;
        for motion in [ID, [3, 4, 5, -81, 109]] {
            let job = recipe(&stock, &holes, height, motion);
            let selected = plan_with_bridges(&job).unwrap();
            assert_eq!(selected.trials[selected.winner].source, Proposal::Extension);
            assert_ne!(selected.refined.report.level, Level::C);
            assert_walls(&selected, &stock, &holes);
            let mark = (score(&selected), selected.winner);
            if let Some(first) = previous {
                assert_eq!(mark, first);
            }
            previous = Some(mark);
            let compiled =
                NativeFeature::compile_locked_section("mixed".into(), job.clone()).unwrap();
            assert_eq!(compiled.body(), &selected.refined.body);
            let original = compiled.to_json();
            let mut reopened = NativeFeature::from_json(&original).unwrap();
            reopened.body().export_step().unwrap();
            reopened.body().export_step_split_edges().unwrap();
            let raised = recipe(&stock, &holes, height + 1, motion);
            reopened.edit_locked_section(raised).unwrap();
            assert_eq!(reopened.body().interfaces, compiled.body().interfaces);
            let mut back = NativeFeature::from_json(&reopened.to_json()).unwrap();
            back.edit_locked_section(job).unwrap();
            assert_eq!(back.to_json(), original);
        }
    }
}

#[test]
fn a_mixed_layout_still_requires_the_corner_reserve() {
    use solidcraft_trivariate::section_patches::search::Reject;
    let stock = vec![[0, 0], [200, 0], [200, 140], [0, 140]];
    let holes = [
        vec![[95, 20], [109, 20], [109, 24], [99, 24], [99, 30], [95, 30]],
        vec![[19, 71], [27, 55], [42, 62]],
        vec![
            [43, 105],
            [79, 105],
            [79, 131],
            [70, 131],
            [70, 114],
            [52, 114],
            [52, 131],
            [43, 131],
        ],
    ];
    for motion in [ID, [3, 4, 5, -81, 109]] {
        let job = recipe(&stock, &holes, 18, motion);
        let original = job.clone();
        let Err(Refusal::NoPlan { trials, .. }) = plan_with_bridges(&job) else {
            panic!("a reserve violation must not be published")
        };
        let mixed = trials
            .iter()
            .filter(|t| t.source == Proposal::Extension)
            .collect::<Vec<_>>();
        assert_eq!(mixed.len(), 2);
        assert!(mixed
            .iter()
            .all(|trial| trial.result == Err(Reject::Reserve)));
        assert_eq!(job, original);
    }
}

// A partial interface returns the cut t to 7t/16 around four parents.
// A conforming tensor view cannot terminate. This must not invalidate the
// original body, force a new search, or silently change the STEP view.
#[test]
fn a_contracting_cut_cycle_does_not_invalidate_the_design_shell() {
    let stock = vec![[0, 0], [200, 0], [200, 140], [0, 140]];
    let holes = [
        vec![
            [126, 62],
            [88, 62],
            [88, 30],
            [97, 30],
            [97, 53],
            [117, 53],
            [117, 30],
            [126, 30],
        ],
        vec![
            [185, 100],
            [161, 100],
            [161, 95],
            [180, 95],
            [180, 80],
            [185, 80],
        ],
        vec![[143, 20], [147, 6], [158, 6], [165, 21]],
        vec![
            [48, 60],
            [48, 38],
            [62, 38],
            [62, 43],
            [53, 43],
            [53, 55],
            [62, 55],
            [62, 60],
        ],
    ];
    for motion in [ID, [3, 4, 5, -81, 109]] {
        let job = recipe(&stock, &holes, 17, motion);
        let selected = plan_with_bridges(&job).unwrap();
        assert_walls(&selected, &stock, &holes);
        assert_eq!(score(&selected), (false, 35, 16, 49, 15));
        let body = selected.refined.body;
        let saved = body.to_json();
        assert!(body.conforming_partition_shape(4096).is_err());
        assert!(body.export_step().is_err());
        body.export_step_split_edges().unwrap();
        assert_eq!(body.to_json(), saved);
    }
}
