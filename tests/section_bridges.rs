//! Opt-in P3: the same boundary, support guard, closure, and volume tests.
#[path = "references/stations/mod.rs"]
mod data;
use data::{poly, sketch};
use solidcraft_trivariate::{
    json::{parse, Json},
    nurbs_body::NurbsBody,
    section_patches::{
        quality::Level,
        search::{
            bridge_inventory, plan_section, plan_with_bridges, Proposal, Refusal, Selected, Stop,
        },
    },
};

const PLATE: &str =
    include_str!("../docs/results/planar-external-review/inputs/two_triangles.recipe.json");
const OFFSET: &str = include_str!("counterexamples/nearest_wall_ring.recipe.json");
const ID: [i64; 5] = [1, 0, 1, 0, 0];
type Shape = Vec<[i64; 2]>;
fn polygon(j: &Json) -> Shape {
    j.field("vertices")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|p| {
            let v = p.items().unwrap();
            [0, 1].map(|i| v[i].number().unwrap())
        })
        .collect()
}
fn recipe(outer: &Shape, holes: &[Shape], height: i64, [x, y, s, tx, ty]: [i64; 5]) -> Json {
    let wall = |i, p: &Shape, cut| {
        let xy: Shape = p
            .iter()
            .map(|[a, b]| [x * a - y * b + tx, y * a + x * b + ty])
            .collect();
        poly(&format!("loop{i}"), &xy, cut)
    };
    let h = height * s;
    let cuts = holes
        .iter()
        .enumerate()
        .map(|(i, p)| wall(i + 1, p, Some(h)))
        .collect::<Vec<_>>();
    sketch(&wall(0, outer, None), &cuts, h)
}
fn witness(text: &str, motion: [i64; 5]) -> Json {
    let j = parse(text).unwrap();
    recipe(
        &polygon(j.field("outer").unwrap()),
        &j.field("cuts")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(polygon)
            .collect::<Vec<_>>(),
        j.field("height_mm").unwrap().number().unwrap(),
        motion,
    )
}
fn score(s: &Selected) -> (bool, usize, usize, usize, usize) {
    let cert = &s.refined.report;
    let body = &s.refined.body;
    assert!(cert.volume_ceiling <= 50);
    assert_eq!(cert.after, body.validate_structure().unwrap().spans);
    assert_eq!(cert.grids.len(), body.parents.len());
    assert_eq!(body.interfaces, s.initial.interfaces);
    body.validate_interface_orientation().unwrap();
    assert_eq!(NurbsBody::from_json(&body.to_json()).unwrap(), *body);
    (
        cert.level == Level::C,
        cert.after,
        cert.grids.len(),
        cert.volume_ceiling,
        cert.angle_ceiling,
    )
}
fn compare(input: &Json) -> Selected {
    let initial = plan_section(input).unwrap();
    let extended = plan_with_bridges(input).unwrap();
    assert!(extended.trials.starts_with(&initial.trials));
    assert!(score(&extended) <= score(&initial));
    extended
}
fn bridge_pair(input: &Json, selected: &Selected, expected: [&str; 2]) {
    // Do not infer the walls merely from the number of spans. A competing
    // nearer pair also has an excellent isolated central map.
    let (inventory, stop) = bridge_inventory(input).unwrap();
    assert_eq!(stop, Stop::Exhausted);
    let retained = &selected.trials[selected.winner];
    assert_eq!(retained.source, Proposal::Bridge);
    assert_eq!(inventory[retained.variant], [expected.map(String::from)]);
    for i in 0..inventory.len() {
        assert!(selected
            .trials
            .iter()
            .any(|t| t.source == Proposal::Bridge && t.variant == i));
    }
    let body = &selected.refined.body;
    let walls = expected.map(|id| {
        let mut pieces = body
            .boundary_regions
            .iter()
            .filter(|r| r.lineage.field("sketch_entity_id").and_then(Json::text) == Ok(id));
        let first = pieces.next().unwrap();
        assert!(pieces.next().is_none());
        assert_eq!(
            first.lineage.field("role").and_then(Json::text),
            Ok("through_wall")
        );
        &first.region
    });
    assert_eq!(walls[0].parent_id, walls[1].parent_id);
    assert_eq!(walls[0].axis, walls[1].axis);
    assert_ne!(walls[0].upper, walls[1].upper);
}
#[test]
fn a_whole_bridge_and_the_more_distant_pair() {
    for (text, max, expected) in [
        (PLATE, 7, ["loop1-e2", "loop2-e0"]),
        (OFFSET, 8, ["loop1-e1", "loop2-e2"]),
    ] {
        let s = compare(&witness(text, ID));
        bridge_pair(&witness(text, ID), &s, expected);
        assert!(score(&s).1 <= max);
        s.refined.body.export_step().unwrap();
        s.refined.body.export_step_split_edges().unwrap();
        for movement in [[1, 0, 1, 47, -91], [0, -1, 1, -17, 33], [3, 4, 5, -11, 53]] {
            let copy = plan_with_bridges(&witness(text, movement)).unwrap();
            bridge_pair(&witness(text, movement), &copy, expected);
            assert_eq!(score(&copy), score(&s));
            assert_eq!(copy.winner, s.winner);
        }
    }
}
#[test]
fn fifty_pairs_and_rotated_copies() {
    let mut state = 0x9387_ad31_u64;
    let mut delta = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 40) % 5) as i64 - 2
    };
    let stock = vec![[0, 0], [144, 0], [144, 96], [0, 96]];
    let mut generated = std::collections::BTreeSet::new();
    while generated.len() < 50 {
        let holes = [
            [[20, 26], [58, 46], [24, 70]],
            [[86, 47], [123, 23], [117, 69]],
        ]
        .map(|pts| pts.map(|[x, y]| [x + delta(), y + delta()]).to_vec());
        if !generated.insert(holes.clone()) {
            continue;
        }
        let h = 20 + delta();
        let run = |motion| plan_with_bridges(&recipe(&stock, &holes, h, motion)).unwrap();
        let s = run(ID);
        let b = run([0, 2, 2, -23, 76]);
        let mut shifted = recipe(&stock, &holes, h, [0, 2, 2, -23, 76]);
        reindex(&mut shifted, 1 + generated.len() % 3, true);
        assert_identical_search(&b, plan_with_bridges(&shifted).unwrap());
        assert_eq!(score(&s), score(&b));
        assert_eq!(s.trials, b.trials);
        assert_eq!(s.winner, b.winner);
        assert!(s
            .trials
            .iter()
            .any(|t| t.source == Proposal::Bridge && t.result.is_ok()));
    }
}
#[test]
fn illegal_inputs_do_not_change_the_document() {
    for input in [
        sketch(
            &poly("stock", &[[0, 0], [96, 0], [96, 50], [0, 50]], None),
            &[data::rect("hole", 12, 13, 12, 8, Some(12))],
            12,
        ),
        sketch(
            &data::rect("stock", 0, 0, 60, 30, None),
            &[
                data::rect("a", 0, 0, 8, 8, Some(12)),
                data::rect("b", 0, 0, 4, 4, Some(12)),
            ],
            12,
        ),
    ] {
        let before = input.clone();
        assert!(matches!(
            plan_with_bridges(&input),
            Err(Refusal::Intake(_) | Refusal::Unsupported(_))
        ));
        assert_eq!(input, before);
    }
}

#[test]
fn a_partial_link_can_win_without_connecting_the_remaining_openings() {
    let stock = vec![[0, 0], [144, 0], [144, 96], [0, 96]];
    let holes =
        [17, 43, 105, 129, 75].map(|x| vec![[x - 9, 35], [x + 9, 35], [x + 9, 61], [x - 9, 61]]);
    let first = recipe(&stock, &holes, 18, ID);
    let (inventory, stop) = bridge_inventory(&first).unwrap();
    assert_eq!(stop, Stop::Exhausted);
    assert_eq!(inventory.len(), 15);
    let winner = compare(&first);
    let trial = &winner.trials[winner.winner];
    assert_eq!(trial.source, Proposal::Bridge);
    assert_eq!(
        inventory[trial.variant],
        [["loop3-e1", "loop4-e3"].map(String::from)]
    );
    let copy = recipe(&stock, &holes, 18, [0, 3, 3, 91, -39]);
    assert_eq!(bridge_inventory(&copy).unwrap(), (inventory, stop));
    let second = plan_with_bridges(&copy).unwrap();
    assert_eq!(score(&winner), score(&second));
    assert_eq!(winner.winner, second.winner);
}

#[test]
fn a_truncated_graph_is_distinct_from_a_failed_certificate() {
    let stock = vec![[0, 0], [108, 0], [108, 84], [0, 84]];
    let holes: Vec<_> = (0..6)
        .map(|i| {
            let x = 18 + i % 3 * 36;
            let y = 21 + i / 3 * 42;
            vec![
                [x - 9, y - 10],
                [x + 9, y - 10],
                [x + 9, y + 10],
                [x - 9, y + 10],
            ]
        })
        .collect();
    let mut previous = None;
    for motion in [ID, [3, 4, 5, 37, -53]] {
        let input = recipe(&stock, &holes, 18, motion);
        let (sets, stop) = bridge_inventory(&input).unwrap();
        assert_eq!(stop, Stop::BudgetReached);
        assert_eq!(sets.len(), 24);
        let selected = plan_with_bridges(&input).unwrap();
        assert_eq!(selected.stop, stop);
        let current = (sets, score(&selected), selected.winner);
        if let Some(first) = &previous {
            assert_eq!(first, &current);
        }
        previous = Some(current);
    }
}

#[test]
fn guarded_convex_cut_recoveries_preserve_design_walls() {
    let stock = vec![[0, 0], [144, 0], [144, 96], [0, 96]];
    for (height, max, points) in [
        (
            23,
            18,
            [
                [[20, 24], [54, 16], [43, 47]],
                [[92, 17], [123, 16], [103, 43]],
                [[52, 78], [70, 51], [88, 74]],
            ],
        ),
        (
            17,
            16,
            [
                [[23, 23], [53, 16], [43, 43]],
                [[87, 17], [117, 21], [104, 47]],
                [[56, 79], [72, 57], [85, 80]],
            ],
        ),
    ] {
        let holes = points.map(|p| p.to_vec());
        for motion in [ID, [0, -2, 2, -17, 39], [3, 4, 5, -71, 29]] {
            let job = recipe(&stock, &holes, height, motion);
            let before = job.clone();
            let s = plan_with_bridges(&job).unwrap();
            assert_eq!(job, before);
            assert_eq!(s.trials[s.winner].source, Proposal::Host);
            assert_eq!(s.refined.report.level, Level::B);
            assert_eq!(score(&s), (false, 12, 12, max, 14));
            assert_eq!(s.initial, s.refined.body);
            assert!(s.trials.iter().any(|t| matches!(
                t.result,
                Err(solidcraft_trivariate::section_patches::search::Reject::Reserve)
            )));
            let mut owners = std::collections::BTreeSet::new();
            for wall in &s.refined.body.boundary_regions {
                if wall.region.axis == 2 {
                    continue;
                }
                let source = &wall.lineage;
                let entity = source.field("sketch_entity_id").unwrap().text().unwrap();
                let op = entity.split_once("-e").unwrap().0;
                if op != "loop0" {
                    assert_eq!(
                        source.field("operation_id").unwrap().text().unwrap(),
                        format!("{op}-op")
                    );
                    assert_eq!(source.field("role").unwrap().text(), Ok("through_wall"));
                }
                owners.insert(entity.to_owned());
            }
            let expected = std::iter::once(&stock)
                .chain(&holes)
                .enumerate()
                .flat_map(|(i, p)| (0..p.len()).map(move |j| format!("loop{i}-e{j}")))
                .collect::<std::collections::BTreeSet<_>>();
            assert_eq!(owners, expected);
            s.refined.body.export_step().unwrap();
            s.refined.body.export_step_split_edges().unwrap();
        }
    }
}

fn reindex(job: &mut Json, offset: usize, inner: bool) {
    fn start(loop_: &mut Json, i: usize) {
        let Json::Object(data) = loop_ else {
            unreachable!()
        };
        for field in ["vertices", "entity_ids"] {
            let Some(Json::Array(a)) = data.get_mut(field) else {
                unreachable!()
            };
            let n = a.len();
            a.rotate_left(i % n);
        }
    }
    let Json::Object(j) = job else { unreachable!() };
    start(j.get_mut("outer").unwrap(), offset);
    if inner {
        let Some(Json::Array(ops)) = j.get_mut("operations") else {
            unreachable!()
        };
        for (i, op) in ops.iter_mut().enumerate() {
            start(op, offset + i);
        }
    }
}

fn assert_identical_search(first: &Selected, next: Selected) {
    assert_eq!(next.trials, first.trials);
    assert_eq!(next.stop, first.stop);
    assert_eq!((next.winner, next.strict), (first.winner, first.strict));
    assert_eq!(next.initial, first.initial);
    assert_eq!(next.refined, first.refined);
}

#[test]
fn starting_vertex_cannot_trade_clearance_for_a_warning() {
    let outer = vec![[0, 0], [144, 0], [144, 96], [0, 96]];
    let holes = [
        vec![[2, 25], [28, 25], [28, 61], [2, 61]],
        vec![[89, 43], [119, 20], [114, 66]],
    ];
    for motion in [ID, [3, 4, 5, -21, 56]] {
        let j = recipe(&outer, &holes, 22, motion);
        let first = plan_with_bridges(&j).unwrap();
        assert_eq!(first.refined.report.level, Level::A);
        for i in 1..outer.len() {
            let mut k = j.clone();
            reindex(&mut k, i, i > 1);
            let before = k.clone();
            assert_identical_search(&first, plan_with_bridges(&k).unwrap());
            assert_eq!(before, k);
        }
    }
}

#[test]
fn a_symmetric_tie_keeps_the_same_wall_identities() {
    let outer = vec![[0, 0], [70, 0], [70, 70], [0, 70]];
    let holes = [vec![[20, 20], [50, 20], [50, 50], [20, 50]]];
    for motion in [ID, [0, -2, 2, 70, -5]] {
        let j = recipe(&outer, &holes, 15, motion);
        let first = plan_with_bridges(&j).unwrap();
        for i in 1..outer.len() {
            let mut k = j.clone();
            reindex(&mut k, i, true);
            assert_identical_search(&first, plan_with_bridges(&k).unwrap());
        }
    }
}

#[test]
fn a_losing_arrangement_keeps_its_physical_score_before_storage() {
    let stock = vec![[0, 0], [144, 0], [144, 96], [0, 96]];
    for (openings, height, proposal, variants, expected) in [
        (
            vec![
                vec![[2, 32], [28, 32], [28, 68], [2, 68]],
                vec![[86, 50], [125, 22], [115, 66]],
            ],
            21,
            Proposal::Original,
            vec![22],
            (Level::C, 11, 42, 2, 37, 39),
        ),
        (
            vec![
                vec![[23, 16], [60, 22], [46, 46]],
                vec![[90, 20], [120, 18], [101, 47]],
                vec![[56, 82], [76, 49], [89, 75]],
            ],
            28,
            Proposal::Slide,
            vec![1, 3],
            (Level::B, 33, 132, 4, 6, 45),
        ),
    ] {
        let plan = |motion| plan_with_bridges(&recipe(&stock, &openings, height, motion)).unwrap();
        let base = plan(ID);
        let moved = plan([3, 4, 5, -71, 29]);
        assert_eq!(base.trials, moved.trials);
        assert_eq!((base.winner, base.strict), (moved.winner, moved.strict));
        for variant in variants {
            let index = base
                .trials
                .iter()
                .position(|t| t.source == proposal && t.variant == variant)
                .unwrap();
            assert_ne!(base.winner, index);
            let r = base.trials[index].result.as_ref().unwrap();
            assert_eq!(
                (
                    r.level,
                    r.before,
                    r.after,
                    r.axial,
                    r.angle_ceiling,
                    r.volume_ceiling
                ),
                expected
            );
        }
        assert_eq!(score(&base), score(&moved));
    }
}

#[test]
fn an_unstorable_winner_refuses_without_making_a_new_choice() {
    use solidcraft_trivariate::section_patches::quality::Failure;
    let stock = vec![[0, 0], [48, 0], [48, 24], [0, 24]];
    for motion in [ID, [3, 4, 5, -71, 29]] {
        let mut job = recipe(&stock, &[], 12, motion);
        assert!(plan_with_bridges(&job).is_ok());
        let Json::Object(fields) = &mut job else {
            unreachable!()
        };
        let h = if motion == ID {
            "12.00000000000000000001"
        } else {
            "60.00000000000000000005"
        };
        fields.insert("height_mm".into(), Json::Number(h.into()));
        let saved = job.clone();
        let refusal = plan_with_bridges(&job).unwrap_err();
        assert!(
            matches!(refusal, Refusal::Persistence(Failure::Storage(_))),
            "{refusal:?}"
        );
        assert_eq!(job, saved);
    }
}

#[path = "section_bridges/replay.rs"]
mod replay;
#[path = "section_bridges/strips.rs"]
mod strips;

#[path = "section_bridges/lattice.rs"]
mod lattice;

#[path = "section_bridges/mixed.rs"]
mod mixed;
#[path = "section_bridges/persistence.rs"]
mod persistence;
