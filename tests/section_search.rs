//! L1 closure over intrinsic intervals, guarded options and free junctions.
#[path = "references/stations/mod.rs"]
mod data;
use data::{circle, poly, rect, sketch};
use solidcraft_trivariate::{
    json::Json,
    nurbs_body::NurbsBody,
    section_patches::{
        quality::Level,
        regular_section,
        search::{plan_section, Proposal, Refusal, Selected},
    },
};

fn u_section([h, z, a, b]: [i64; 4], [x, y, s, tx, ty]: [i64; 5]) -> Json {
    let wall = |id: &str, points: &[[i64; 2]], cut| {
        poly(
            id,
            &points
                .iter()
                .map(|&[u, v]| [x * u - y * v + tx, y * u + x * v + ty])
                .collect::<Vec<_>>(),
            cut,
        )
    };
    let opening = |id, l, t| {
        wall(
            id,
            &[[l, t], [l + 26, t], [l + 26, t + 32], [l, t + 32]],
            Some(s * h),
        )
    };
    let stock = wall(
        "stock",
        &[
            [0, 0],
            [144, 0],
            [144, 96],
            [86, 96],
            [86, z],
            [58, z],
            [58, 96],
            [0, 96],
        ],
        None,
    );
    sketch(&stock, &[opening("a", 17, a), opening("b", 101, b)], s * h)
}
const ID: [i64; 5] = [1, 0, 1, 0, 0];
fn signature(chosen: &Selected) -> (Level, usize, usize, usize, usize) {
    let body = &chosen.refined.body;
    let r = &chosen.refined.report;
    assert_eq!(body.validate_structure().unwrap().spans, r.after);
    assert_eq!(NurbsBody::from_json(&body.to_json()).unwrap(), *body);
    assert!(r.volume_ceiling <= 50);
    assert_eq!(chosen.initial.validate_structure().unwrap().spans, r.before);
    assert_eq!(chosen.initial.interfaces, body.interfaces);
    let (mut joined, mut strict) = (vec![], vec![]);
    for (i, t) in chosen.trials.iter().enumerate() {
        if let Ok(v) = &t.result {
            let key = (v.after, v.grids.len(), v.volume_ceiling, v.angle_ceiling, i);
            joined.push((v.level == Level::C, key));
            strict.push((v.level, key));
        }
    }
    let (_, best) = joined.iter().min().unwrap();
    assert_eq!(best.4, chosen.winner);
    let (_, other) = strict.iter().min().unwrap();
    assert_eq!(other.4, chosen.strict);
    (
        r.level,
        body.parents.len(),
        r.after,
        r.angle_ceiling,
        r.volume_ceiling,
    )
}
#[test]
fn six_gaps_that_missed_every_ray_seed() {
    for row in [
        [26, 43, 41, 44],
        [25, 40, 39, 50],
        [18, 42, 42, 50],
        [28, 46, 49, 48],
        [23, 41, 46, 45],
        [22, 41, 47, 41],
    ] {
        let input = u_section(row, ID);
        assert_eq!(
            regular_section(&input).unwrap_err(),
            "section_patches_separation_refused"
        );
        let init = plan_section(&input).unwrap();
        let sig = signature(&init);
        assert_eq!(sig.0, Level::A);
        assert!(sig.1 <= 9 && sig.2 <= 11);
        assert_ne!(init.trials[init.winner].source, Proposal::Original);
        for mapping in [[1, 0, 1, 70, -25], [0, -1, 1, -7, 11], [3, 4, 5, 21, -40]] {
            let twin = plan_section(&u_section(row, mapping)).unwrap();
            assert_eq!(signature(&twin), sig);
        }
    }
}
#[test]
fn fifty_distinct_notches_have_transform_invariant_rank() {
    let mut state = 0x1921_d403_u64;
    let mut generated = std::collections::BTreeSet::new();
    while generated.len() < 50 {
        let mut next = |n| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 35) as i64 % n
        };
        let row = [18 + next(10), 39 + next(7), 46 + next(7), 46 + next(7)];
        if !generated.insert(row) {
            continue;
        }
        let input = u_section(row, ID);
        let r = plan_section(&input).unwrap();
        let sig = signature(&r);
        let rotated = plan_section(&u_section(row, [0, 3, 3, 89, -17])).unwrap();
        assert_eq!(sig, signature(&rotated));
    }
}
#[test]
fn rejects_unsupported_without_changing_the_recipe() {
    let stock = rect("stock", 0, 0, 70, 44, None);
    let invalid = sketch(&stock, &[rect("hole", 50, 0, 21, 3, Some(12))], 12);
    let blind = sketch(&stock, &[rect("hole", 0, 0, 4, 5, Some(11))], 12);
    let curved = sketch(&stock, &[circle("rim", [0, 0], 5, 12)], 12);
    for job in [invalid, blind, curved] {
        let before = job.to_string();
        assert!(matches!(
            plan_section(&job),
            Err(Refusal::Intake(_) | Refusal::Unsupported(_))
        ));
        assert_eq!(before, job.to_string());
    }
}

#[test]
fn a_slide_improves_an_already_successful_closure() {
    let input = u_section([25, 40, 39, 50], ID);
    let init = plan_section(&input).unwrap();
    let compare = |t: &solidcraft_trivariate::section_patches::search::Trial| {
        let r = t.result.as_ref().ok()?;
        Some((
            r.level == Level::C,
            r.after,
            r.grids.len(),
            r.volume_ceiling,
            r.angle_ceiling,
        ))
    };
    // Another static candidate reaches 7 at **12**, not 11, spans.
    let prior = init
        .trials
        .iter()
        .filter(|t| t.source != Proposal::Slide)
        .filter_map(compare)
        .min();
    assert_eq!(prior, Some((false, 11, 9, 9, 6)));
    let chosen = &init.trials[init.winner];
    assert_eq!(chosen.source, Proposal::Slide);
    assert_eq!(compare(chosen), Some((false, 11, 9, 7, 7)));
}
