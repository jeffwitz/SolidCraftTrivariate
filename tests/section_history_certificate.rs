//! Correspondence between a layered section and its SolidCraft history.

mod history_support;

use history_support::*;
use num_traits::One;
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::Json,
    nurbs_body::layered_section::LayeredSectionInput,
    plane_history::HistoryError,
    rounded_planar_section::RoundedPlanarBlock,
    section_history::{
        certify_section_history, SectionHistoryCertificate, SectionHistoryError,
        DEFAULT_PIECE_BUDGET,
    },
};
use SectionHistoryError::{MaterialAcrossOutline, MaterialDiffers, SeparateMaterial};

fn check(
    input: &LayeredSectionInput,
    document: &Json,
) -> Result<SectionHistoryCertificate, SectionHistoryError> {
    certify_section_history(input, document, DEFAULT_PIECE_BUDGET)
}

fn full_capability_qualification() -> bool {
    [
        "T3_CHECKED_PROFILE",
        "SOLIDCRAFT_FULL_CAPABILITY_QUALIFICATION",
    ]
    .into_iter()
    .any(|name| std::env::var(name).is_ok_and(|value| value == "1"))
}

#[test]
fn six_public_sections_match_their_histories() {
    for name in PUBLIC {
        let (input, document) = public(name);
        let c = check(&input, &document).unwrap_or_else(|e| panic!("{name}: {e}"));
        let used: usize = c.pieces.iter().sum();
        assert!(10 * used < DEFAULT_PIECE_BUDGET, "{name}: {used} pieces");
        assert_eq!(c.at_tolerance[0], 0, "{name}");
        assert!(c.maximum_deviation_mm < 1.0e-3, "{name}");
    }
}

#[test]
fn public_sections_match_when_turned_scaled_and_shifted() {
    const ROUTINE: [&str; 2] = ["rod_tangent", "tube_on_plate"];
    let names = if full_capability_qualification() {
        &PUBLIC[..]
    } else {
        &ROUTINE[..]
    };
    for &name in names {
        let (input, document) = public(name);
        for quarters in 0..4 {
            for power in [-6, 0, 6] {
                let motion = Motion::new(quarters, power, [1_017, -2_003, 509]);
                let moved = motion.history(&document);
                check(&motion.section(&input), &moved)
                    .unwrap_or_else(|e| panic!("{name}, {motion:?}: {e}"));
            }
        }
        if full_capability_qualification() {
            eprintln!("qualification: transformed public fixture {name}");
        }
        // The history turned alone is another part.
        let alone = Motion::new(1, 0, [1, 0, 0]).history(&document);
        assert!(check(&input, &alone).is_err(), "{name}");
    }
}

#[test]
fn every_forgotten_operation_is_refused() {
    for name in PUBLIC {
        let (input, document) = public(name);
        for k in 0..commands(&mut document.clone()).len() {
            let mut damaged = document.clone();
            let mut removed = commands(&mut damaged).remove(k);
            if feature(&mut removed).field("type").unwrap().text().unwrap() != "sketch" {
                assert!(check(&input, &damaged).is_err(), "{name}: operation {k}");
            }
        }
    }
}

#[test]
fn a_block_removed_or_a_layer_inverted_is_refused() {
    for name in PUBLIC {
        let (input, document) = public(name);
        for k in (0..input.blocks.len()).step_by(7) {
            let mut inverted = input.clone();
            inverted.material[k][0] ^= true;
            let found = check(&inverted, &document);
            assert!(
                matches!(found, Err(MaterialDiffers { layer: 0, .. })),
                "{name}: block {k}"
            );
            if input.material[k].contains(&true) {
                let mut short = input.clone();
                short.blocks.remove(k);
                short.material.remove(k);
                // Step 3 sees this error, unless the section itself is no
                // longer certified.
                let found = check(&short, &document);
                assert!(
                    matches!(
                        found,
                        Err(MaterialAcrossOutline { .. } | SectionHistoryError::Section(_))
                    ),
                    "{name}: block {k}: {found:?}"
                );
            }
        }
    }
}

#[test]
fn material_that_does_not_touch_the_section_is_refused() {
    let (input, document) = public("rod_tangent");
    let disc = |op: &str, x: Q, r: i64| cylinder(op, [x, q(0), q(0)], &q(r), &q(94));
    let with = |steps: &[Json]| {
        let mut out = document.clone();
        commands(&mut out).extend_from_slice(steps);
        check(&input, &out)
    };
    let boss = disc("join", q(900), 6);
    assert!(matches!(
        with(std::slice::from_ref(&boss)),
        Err(SeparateMaterial { .. })
    ));
    // Most of the loop bounds nothing: one witness per loop is not enough.
    let bite = disc("cut", Q::new(1801.into(), 2.into()), 6);
    assert!(matches!(
        with(&[boss.clone(), bite]),
        Err(SeparateMaterial { .. })
    ));
    // Removed whole, the boss leaves no trace and the section is right again.
    assert!(with(&[boss, disc("cut", q(900), 7)]).is_ok());
}

#[test]
fn a_stock_wider_than_the_section_is_refused() {
    let directory = "section_history/half_stock";
    let input = LayeredSectionInput::from_documents(
        &read_counterexample(&format!("{directory}/blocks.json")),
        &read_counterexample(&format!("{directory}/layers.json")),
    )
    .unwrap();
    let found = check(
        &input,
        &read_counterexample(&format!("{directory}/history.json")),
    );
    assert!(
        matches!(found, Err(MaterialAcrossOutline { layer: 0, .. })),
        "{found:?}"
    );
}

/// Sizes that a history gives, by operation.
fn sizes(f: &mut Json) -> Vec<&mut Json> {
    let Json::Object(members) = f else {
        panic!("feature")
    };
    let keys = ["length", "width", "radius"];
    members
        .iter_mut()
        .filter(|(k, _)| keys.contains(&k.as_str()))
        .map(|(_, v)| v)
        .collect()
}

/// Straight, circular and mixed families, in every quarter turn and at three
/// scales. A change of one part in a hundred thousand is refused.
#[test]
fn generated_families_match_and_near_misses_are_refused() {
    let families: [fn(&mut Draw) -> Part; 3] = [grid, tube, half_ring];
    let seeds = if full_capability_qualification() {
        24
    } else {
        2
    };
    for (family, seed) in (0..3).flat_map(|f| (1..=seeds).map(move |s| (f, s))) {
        let mut draw = Draw::new(100 * family as u64 + seed);
        let (input, steps) = families[family](&mut draw);
        let shift = [0; 3].map(|_| draw.below(400) - 200);
        let motion = Motion::new(seed as u8 % 4, [-6, 0, 6][seed as usize % 3], shift);
        let label = format!("family {family}, seed {seed}, {motion:?}");
        let section = motion.section(&input);
        let document = motion.history(&history(steps));
        check(&section, &document).unwrap_or_else(|e| panic!("{label}: {e}"));

        let wider = Q::new(100_001.into(), 100_000.into());
        for k in 0..commands(&mut document.clone()).len() {
            let mut fewer = document.clone();
            commands(&mut fewer).remove(k);
            assert!(
                check(&section, &fewer).is_err(),
                "{label}: step {k} removed"
            );
            let count = sizes(feature(&mut commands(&mut document.clone())[k])).len();
            for size in 0..count {
                let mut near = document.clone();
                let value = &mut *sizes(feature(&mut commands(&mut near)[k])).swap_remove(size);
                *value = decimal(&(number(value) * &wider));
                assert!(
                    check(&section, &near).is_err(),
                    "{label}: step {k}, size {size}"
                );
            }
        }
        // Widen the section alone, about the origin.
        let mut near = section.clone();
        for c in near.blocks.iter_mut().flat_map(|b| &mut b.controls) {
            (c[0], c[1]) = (&c[0] * &wider, &c[1] * &wider);
        }
        assert!(check(&near, &document).is_err(), "{label}: section widened");
        if full_capability_qualification() && seed % 6 == 0 {
            eprintln!("qualification: completed family {family}, seed {seed}");
        }
    }

    // The inner and outer source circles differ in radius by six orders of
    // magnitude. A missing small inner cell must not inherit the large outer
    // curve's much wider absolute tolerance.
    let (section, steps) = tube_with_radii(q(1), q(2), q(1_000_000), q(4), q(8));
    let document = history(steps);
    check(&section, &document).expect("extreme but admitted curve-size ratio");
    let mut missing_small_cell = section;
    missing_small_cell.material[0][0] = false;
    assert!(check(&missing_small_cell, &document).is_err());
}

#[test]
fn an_input_that_is_not_certified_is_refused_first() {
    let (input, document) = public("rod_tangent");
    // A block twice: the section is not one plane domain.
    let mut twice = input.clone();
    twice.blocks.push(input.blocks[0].clone());
    twice.material.push(input.material[0].clone());
    assert!(matches!(
        check(&twice, &document),
        Err(SectionHistoryError::Section(_))
    ));
    // A block turned inside out.
    let mut folded = input.clone();
    let [rows, columns] = folded.blocks[0].degrees;
    let c = &mut folded.blocks[0].controls;
    *c = (0..=rows)
        .rev()
        .flat_map(|i| (0..=columns).map(move |j| (i, j)))
        .map(|(i, j)| c[i * (columns + 1) + j].clone())
        .collect();
    assert!(matches!(
        check(&folded, &document),
        Err(SectionHistoryError::Section(_))
    ));

    // The same square, from a loop that crosses itself at its middle.
    let corner = |x: i64, y: i64| [q(x), q(y), Q::one()];
    let block = RoundedPlanarBlock {
        degrees: [1, 1],
        controls: vec![corner(0, 0), corner(0, 8), corner(8, 0), corner(8, 8)],
    };
    let square = LayeredSectionInput {
        blocks: vec![block],
        heights: vec![q(0), q(1)],
        material: vec![vec![true]],
    };
    let points = [[0, 0], [8, 8], [8, 0], [0, 8]].map(|p| p.map(q));
    let sides = [0, 1, 2, 3].map(|i| Drawn::Line(i, (i + 1) % 4));
    let eight = history(extrusion("new_body", 1, &points, &sides, [q(0), q(1)]));
    let found = check(&square, &eight);
    assert!(
        matches!(
            found,
            Err(SectionHistoryError::History(
                HistoryError::ProfileNotCertified(_)
            ))
        ),
        "{found:?}"
    );
}

#[test]
fn a_height_or_a_spent_budget_is_reported_as_such() {
    let (input, document) = public("rod_tangent");
    let mut shorter = document.clone();
    let last = feature(commands(&mut shorter).last_mut().unwrap());
    *member(member(last, "extent"), "distance") = Json::String("93".to_owned());
    assert_eq!(
        check(&input, &shorter),
        Err(SectionHistoryError::HeightIsNotALayerLimit)
    );
    let found = certify_section_history(&input, &document, 10);
    assert!(matches!(
        found,
        Err(SectionHistoryError::Undecided { budget: 10, .. })
    ));
}

/// A strip thinner than the tolerance of a very long curve. It crosses the
/// contour where two tangent curves meet: two lines, then two quarters of one
/// circle. Each curve alone ends within the tolerance of the strip.
#[test]
fn a_thin_strip_across_a_tangent_joint_is_not_taken_whole() {
    let half = Q::new(1.into(), 2_000.into());
    let strip = |low: Q| {
        let at = |x: &Q, y: &Q| [x.clone(), y.clone(), Q::one()];
        let (left, top) = (-&half, q(1));
        LayeredSectionInput {
            blocks: vec![RoundedPlanarBlock {
                degrees: [1, 1],
                controls: vec![
                    at(&left, &low),
                    at(&left, &top),
                    at(&half, &low),
                    at(&half, &top),
                ],
            }],
            heights: vec![q(0), q(1)],
            material: vec![vec![true]],
        }
    };
    let trimmed = |mut steps: Vec<Json>| {
        // Short sides near the strip: their own tolerance is far below its
        // width. The last box removes what is left of the disc.
        let mut cut = |x: Q, y: i64, w: Q, h: i64| {
            steps.push(cuboid("cut", [x, q(y), q(0)], [w, q(h), q(1)]));
        };
        cut(q(-1_100), -5, q(1_100) - &half, 10);
        cut(half.clone(), -5, q(1_100), 10);
        cut(q(-5), 1, q(10), 5);
        cut(q(-1_100), 4, q(2_200), 3_000);
        history(steps)
    };
    let points = [[-1_000, 0], [0, 0], [1_000, 0], [1_000, 2], [-1_000, 2]].map(|p| p.map(q));
    let sides: Vec<_> = (0..5).map(|i| Drawn::Line(i, (i + 1) % 5)).collect();
    let lines = trimmed(extrusion("new_body", 1, &points, &sides, [q(0), q(1)]));
    let base = [q(0), q(1_000), q(0)];
    let disc = trimmed(vec![cylinder("new_body", base, &q(1_000), &q(1))]);
    for (name, document) in [("lines", lines), ("disc", disc)] {
        check(&strip(q(0)), &document).unwrap_or_else(|e| panic!("{name}: {e}"));
        for tenths in [-9, -5, -1, 1, 5] {
            let found = check(&strip(Q::new(tenths.into(), 10.into())), &document);
            assert!(found.is_err(), "{name}, {tenths}: {found:?}");
        }
    }
}
