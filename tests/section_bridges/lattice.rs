//! The primitive lattices of the two opposite side pairs have determinant
//! ab+1. With gcd(a²+1, b−a) = 1 there is no further common divisor.
use super::*;

fn slanted(a: i64, b: i64) -> Shape {
    vec![[0, 0], [a, 1], [a - 1, b + 1], [-1, b]]
}

#[test]
fn fifty_centered_lattices_and_similarities() {
    use num_integer::Integer;
    let mut state = 0x7db0_9ea5_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        65 + ((state >> 33) % 25) as i64
    };
    let mut seen = std::collections::BTreeSet::new();
    while seen.len() < 50 {
        let (a, b) = (next(), next());
        if (a * a + 1).gcd(&(b - a)) != 1 || !seen.insert((a, b)) {
            continue;
        }
        assert!(a * b + 1 > 4096 && a * b + 1 < 8192);
        let shape = slanted(a, b);
        let mut first = None;
        for motion in [ID, [3, 4, 5, -281, 39]] {
            let mut j = recipe(&shape, &[], 23, motion);
            let selected = plan_with_bridges(&j).unwrap();
            assert_eq!(selected.refined.report.level, Level::A);
            let mark = (score(&selected), selected.winner);
            if let Some(prev) = first {
                assert_eq!(mark, prev);
            }
            first = Some(mark);
            // Exactly the input corners, not a reconstruction in centered units.
            let mut expected = polygon(j.field("outer").unwrap());
            expected.sort();
            let mut actual = vec![];
            for &[x, y, z, w] in &selected.refined.body.parents[0].controls {
                if z == 0 {
                    assert_eq!((x % w, y % w), (0, 0));
                    actual.push([x / w, y / w]);
                }
            }
            actual.sort();
            assert_eq!(actual, expected);
            reindex(&mut j, 1 + seen.len() % 3, true);
            assert_identical_search(&selected, plan_with_bridges(&j).unwrap());
        }
    }
}

#[test]
fn irreducible_width_over_the_whole_diameter_still_refuses() {
    for motion in [ID, [3, 4, 5, 131, -67]] {
        let mut j = recipe(&slanted(97, 98), &[], 21, motion);
        for _ in 0..4 {
            reindex(&mut j, 1, false);
            let before = j.clone();
            assert!(matches!(
                plan_with_bridges(&j),
                Err(Refusal::Unsupported(
                    "curved_skeleton_extent_exceeds_planner_range"
                ))
            ));
            assert_eq!(j, before);
        }
    }
}

#[test]
fn a_skew_stock_with_three_openings_keeps_its_physical_coordinates() {
    let outer = vec![[11, 2], [134, 16], [159, 60], [129, 107], [30, 105]];
    let holes = [
        vec![[121, 81], [126, 76], [135, 85], [125, 90]],
        vec![[102, 71], [114, 69], [116, 81], [103, 87]],
        vec![[118, 33], [130, 22], [138, 39]],
    ];
    for motion in [ID, [3, 4, 5, -81, 92]] {
        let mut j = recipe(&outer, &holes, 24, motion);
        let selected = plan_with_bridges(&j).unwrap();
        assert_eq!(
            (selected.refined.report.level, selected.refined.report.after),
            (Level::B, 13)
        );
        reindex(&mut j, 2, true);
        assert_identical_search(&selected, plan_with_bridges(&j).unwrap());
    }
}
