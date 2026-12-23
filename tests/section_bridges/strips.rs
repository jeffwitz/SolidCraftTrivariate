//! Orthogonal material intervals stop at the next wall, not at the box.
use super::*;

#[test]
fn fifty_reentrant_openings_and_similarities() {
    let mut state = 0x5794_c7be_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 34) % 7) as i64
    };
    let mut seen = std::collections::BTreeSet::new();
    let stock = vec![[0, 0], [134, 0], [134, 92], [0, 92]];
    while seen.len() < 50 {
        let (x, y, w, h, t) = (
            31 + next(),
            24 + next(),
            31 + next(),
            32 + next(),
            9 + next(),
        );
        if !seen.insert((x, y, w, h, t)) {
            continue;
        }
        let inner = [vec![
            [x, y],
            [x + w, y],
            [x + w, y + t],
            [x + t, y + t],
            [x + t, y + h],
            [x, y + h],
        ]];
        let mut first = None;
        for motion in [ID, [3, 4, 5, -143, 109]] {
            let mut j = recipe(&stock, &inner, 22, motion);
            let selected = plan_with_bridges(&j).unwrap();
            let extended: Vec<_> = selected
                .trials
                .iter()
                .filter(|t| t.source == Proposal::Extension)
                .collect();
            assert_eq!(extended.len(), 2);
            for trial in extended {
                let report = trial.result.as_ref().unwrap();
                assert!(report.angle_ceiling <= 2);
                assert_eq!(report.level, Level::A);
            }
            let mark = (score(&selected), selected.winner);
            if let Some(prev) = first {
                assert_eq!(mark, prev);
            }
            first = Some(mark);
            reindex(&mut j, 1 + seen.len() % 3, true);
            assert_identical_search(&selected, plan_with_bridges(&j).unwrap());
        }
    }
}

#[test]
fn no_axis_snapping_or_opening_in_contact() {
    let stock = vec![[0, 0], [134, 0], [134, 92], [0, 92]];
    for motion in [ID, [3, 4, 5, -143, 109]] {
        let mut hole = vec![[25, 24], [63, 24], [63, 33], [36, 33], [36, 53], [26, 53]];
        let skew = recipe(&stock, &[hole.clone()], 22, motion);
        let trials = match plan_with_bridges(&skew) {
            Ok(s) => s.trials,
            Err(Refusal::NoPlan { trials, .. }) => trials,
            Err(e) => panic!("unexpected: {e:?}"),
        };
        assert!(trials.iter().all(|t| t.source != Proposal::Extension));
        hole[0][0] = 0;
        hole[5][0] = 0;
        let touch = recipe(&stock, &[hole], 22, motion);
        let saved = touch.clone();
        assert!(plan_with_bridges(&touch).is_err());
        assert_eq!(saved, touch);
    }
}

#[test]
fn perpendicular_passages_reach_the_next_wall() {
    // External review regression: the old search found no plan for either copy.
    let stock = vec![[0, 0], [144, 0], [144, 96], [0, 96]];
    let holes = [
        vec![
            [118, 65],
            [138, 65],
            [138, 69],
            [122, 69],
            [122, 79],
            [118, 79],
        ],
        vec![
            [115, 22],
            [115, 44],
            [111, 44],
            [111, 26],
            [105, 26],
            [105, 22],
        ],
    ];
    for motion in [ID, [3, 4, 5, -281, 39]] {
        let mut j = recipe(&stock, &holes, 22, motion);
        let selected = plan_with_bridges(&j).unwrap();
        assert_eq!(selected.trials[selected.winner].source, Proposal::Extension);
        assert_eq!(score(&selected), (false, 19, 9, 27, 2));
        assert_eq!(selected.refined.report.level, Level::A);
        reindex(&mut j, 2, true);
        assert_identical_search(&selected, plan_with_bridges(&j).unwrap());
    }
}
