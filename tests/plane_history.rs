//! Exact reading of a SolidCraft history.

mod history_support;

use history_support::*;
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::Json,
    nurbs_body::layered_section::LayeredSectionInput,
    plane_history::{HistoryError, PlaneHistory},
    rounded_planar_section::RoundedPlanarBlock,
};
use Drawn::{Arc, Circle, Line};

fn outline(points: &[[i64; 2]], curves: &[Drawn]) -> Result<PlaneHistory, HistoryError> {
    let points: Vec<[Q; 2]> = points.iter().map(|p| p.map(q)).collect();
    PlaneHistory::read(&history(extrusion(
        "new_body",
        1,
        &points,
        curves,
        [q(0), q(1)],
    )))
}

fn polygon(points: &[[i64; 2]]) -> Result<PlaneHistory, HistoryError> {
    let n = points.len();
    outline(
        points,
        &(0..n).map(|i| Line(i, (i + 1) % n)).collect::<Vec<_>>(),
    )
}

fn not_certified(found: Result<PlaneHistory, HistoryError>, name: &str) {
    assert!(
        matches!(found, Err(HistoryError::ProfileNotCertified(_))),
        "{name}: {found:?}"
    );
}

#[test]
fn profiles_that_cross_or_touch_are_not_certified() {
    // Both diagonals cross at their exact middle: every dyadic cut makes an
    // end there, which is no vertex of the sketch.
    not_certified(polygon(&[[0, 0], [8, 8], [8, 0], [0, 8]]), "figure eight");
    not_certified(
        polygon(&[[0, 0], [9, 6], [9, 0], [0, 4]]),
        "figure eight, other crossing",
    );
    // The third point lies on the first side, at its middle.
    not_certified(
        polygon(&[[0, 0], [8, 0], [8, 8], [4, 0], [0, 8]]),
        "self contact",
    );
    let circles =
        |c: [[i64; 2]; 2], r: [i64; 2]| outline(&c, &[Circle(0, q(r[0])), Circle(1, q(r[1]))]);
    not_certified(
        circles([[0, 0], [10, 0]], [5, 5]),
        "circles tangent outside",
    );
    not_certified(circles([[0, 0], [3, 0]], [5, 2]), "circles tangent inside");
    not_certified(circles([[0, 0], [6, 0]], [5, 5]), "circles that cross");
    not_certified(circles([[0, 0], [0, 0]], [5, 5]), "the same circle twice");
    let twice = [[0, 0], [8, 0], [0, 8], [0, 0], [8, 0], [0, 8]];
    let sides = [
        Line(0, 1),
        Line(1, 2),
        Line(2, 0),
        Line(3, 4),
        Line(4, 5),
        Line(5, 3),
    ];
    not_certified(outline(&twice, &sides), "the same triangle twice");
    // Two triangles that share one vertex.
    let star = [
        Line(0, 1),
        Line(1, 2),
        Line(2, 0),
        Line(0, 3),
        Line(3, 4),
        Line(4, 0),
    ];
    not_certified(
        outline(&[[0, 0], [4, 0], [4, 4], [-4, 0], [-4, -4]], &star),
        "shared vertex",
    );
    // A line through a half disc, from a vertex to the arc.
    let arc_and_back = [[5, 0], [-5, 0], [0, 0], [3, 4]];
    let sides = [Arc(0, 1, 2), Line(1, 3), Line(3, 0)];
    not_certified(outline(&arc_and_back, &sides), "vertex on the arc");
}

#[test]
fn nested_or_malformed_profiles_are_refused() {
    let refused = |found: Result<PlaneHistory, HistoryError>, name: &str| {
        assert!(
            matches!(found, Err(HistoryError::Unsupported(_))),
            "{name}: {found:?}"
        );
    };
    refused(
        outline(&[[0, 0]], &[Circle(0, q(5)), Circle(0, q(2))]),
        "nested circles",
    );
    refused(
        outline(&[[0, 0], [1, 0], [1, 1]], &[Line(0, 1), Line(1, 2)]),
        "open loop",
    );
    refused(
        outline(&[[0, 0], [1, 0]], &[Line(0, 0), Line(0, 1)]),
        "empty line",
    );
    refused(
        outline(&[[5, 0], [-6, 0], [0, 0]], &[Arc(0, 1, 2), Line(1, 0)]),
        "two radii",
    );
}

#[test]
fn tangent_joints_of_one_loop_are_read() {
    // A slot: lines tangent to arcs at four vertices.
    let points = [[0, -2], [9, -2], [9, 2], [0, 2], [0, 0], [9, 0]];
    let sides = [Line(0, 1), Arc(1, 2, 5), Line(2, 3), Arc(3, 0, 4)];
    let slot = history(extrusion(
        "new_body",
        1,
        &points.map(|p| p.map(q)),
        &sides,
        [q(0), q(1)],
    ));
    for quarters in 0..4 {
        for power in [-6, 0, 6] {
            let motion = Motion::new(quarters, power, [3, -5, 7]);
            let moved = PlaneHistory::read(&motion.history(&slot)).unwrap();
            // Points in the left cap, past it, and in the corner of its box.
            for (at, expected) in [([-1, 0], true), ([-3, 0], false), ([5, 1], true)] {
                let (p, z) = motion.place(at.map(q), &Q::new(1.into(), 2.into()));
                assert_eq!(
                    moved.material_at(&p, &z),
                    Some(expected),
                    "{motion:?} {at:?}"
                );
            }
            let corner = [
                Q::new((-19).into(), 10.into()),
                Q::new((-19).into(), 10.into()),
            ];
            let (p, z) = motion.place(corner, &Q::new(1.into(), 2.into()));
            assert_eq!(moved.material_at(&p, &z), Some(false), "{motion:?} corner");
        }
    }
}

#[test]
fn material_follows_the_order_of_the_operations() {
    let disc = |op: &str, r: i64, z: i64, h: i64| cylinder(op, [0, 0, z].map(q), &q(r), &q(h));
    let read = PlaneHistory::read(&history(vec![
        disc("new_body", 9, 0, 10),
        disc("cut", 5, 2, 6),
        disc("join", 2, 0, 10),
    ]))
    .unwrap();
    let at = |x: i64, z: i64| read.material_at(&[q(x), q(0)], &q(z));
    assert_eq!(
        [at(0, 1), at(3, 1), at(3, 5), at(1, 5), at(7, 5)].map(Option::unwrap),
        [true, true, false, true, true]
    );
    assert_eq!([at(0, 11), at(30, 5)], [Some(false); 2]);
    // On a curve that matters, on a height, and on a curve that does not.
    assert_eq!([at(9, 5), at(5, 5), at(0, 8)], [None; 3]);
    assert_eq!(at(2, 1), Some(true));
    seeded_histories_keep_membership_under_rigid_motion_and_scale();
}

fn block_centre(block: &RoundedPlanarBlock) -> [Q; 2] {
    let half = Q::new(1.into(), 2.into());
    let (point, _) = solidcraft_trivariate::exact::bezier::evaluate_tensor(
        [block.degrees[0], block.degrees[1], 0],
        &block.controls,
        &[half.clone(), half, Q::from_integer(0.into())],
    )
    .expect("valid tensor block");
    [point[0].clone() / &point[2], point[1].clone() / &point[2]]
}

fn interior_probe(section: &LayeredSectionInput) -> ([Q; 2], Q) {
    for (block, layers) in section.blocks.iter().zip(&section.material) {
        for (layer, &material) in layers.iter().enumerate() {
            if material {
                let z = (&section.heights[layer] + &section.heights[layer + 1])
                    / Q::from_integer(2.into());
                return (block_centre(block), z);
            }
        }
    }
    panic!("generated section must contain material");
}

fn check_motion(section: &LayeredSectionInput, document: &Json, motion: Motion) {
    let original = PlaneHistory::read(document).expect("admitted source history");
    let (point, z) = interior_probe(section);
    assert_eq!(original.material_at(&point, &z), Some(true));
    let far = [&point[0] + q(1_000_000), &point[1] - q(1_000_000)];
    assert_eq!(original.material_at(&far, &z), Some(false));

    let transformed = PlaneHistory::read(&motion.history(document))
        .expect("rigidly moved and uniformly scaled history");
    let (moved_point, moved_z) = motion.place(point, &z);
    assert_eq!(transformed.material_at(&moved_point, &moved_z), Some(true));
    let moved_far = motion.place(far, &z).0;
    assert_eq!(transformed.material_at(&moved_far, &moved_z), Some(false));
}

fn check_all_poses(section: &LayeredSectionInput, document: &Json) {
    for quarters in 0..4 {
        for power in [-6, 0, 6] {
            check_motion(section, document, Motion::new(quarters, power, [3, -5, 7]));
        }
    }
}

fn seeded_histories_keep_membership_under_rigid_motion_and_scale() {
    for seed in 0..50 {
        let mut draw = Draw::new(seed + 1);
        let (section, steps) = match seed % 3 {
            0 => grid(&mut draw),
            1 => tube(&mut draw),
            _ => half_ring(&mut draw),
        };
        check_all_poses(&section, &history(steps));
    }
    for name in PUBLIC {
        let (section, document) = public(name);
        check_all_poses(&section, &document);
    }
}

#[test]
fn a_field_that_is_not_known_refuses() {
    let (_, document) = public("rod_tangent");
    assert!(PlaneHistory::read(&document).is_ok());
    let edit = |key: &str, value: Json| {
        let mut out = document.clone();
        let Json::Object(f) = feature(commands(&mut out).last_mut().unwrap()) else {
            panic!()
        };
        f.insert(key.to_owned(), value);
        PlaneHistory::read(&out)
    };
    let text = |t: &str| Json::String(t.to_owned());
    for (key, value) in [
        ("type", text("fillet")),
        ("operation", text("intersect")),
        ("body_names", Json::Array(vec![text("Another body")])),
        ("taper", text("5 deg")),
    ] {
        assert!(
            matches!(edit(key, value), Err(HistoryError::Unsupported(_))),
            "{key}"
        );
    }
    for (key, value) in [
        ("direction", "negative"),
        ("distance", "width * 2"),
        ("distance", "-5"),
    ] {
        let mut out = document.clone();
        *member(
            member(feature(commands(&mut out).last_mut().unwrap()), "extent"),
            key,
        ) = text(value);
        let found = PlaneHistory::read(&out);
        assert!(
            matches!(found, Err(HistoryError::Unsupported(_))),
            "{key} {value}"
        );
    }
}

/// The worst point of the tolerance: a saved arc end misses its circle by
/// nearly half the tolerance, and the point passes this end on the other side.
#[test]
fn the_reported_tolerance_covers_the_rounded_end_of_an_arc() {
    let nano = |v: i64| Q::new(v.into(), 1_000_000_000.into());
    let end = q(2) - nano(990);
    let points = [[q(2), q(0)], [q(0), end.clone()], [q(0), q(0)]];
    let sides = [Arc(0, 1, 2), Line(1, 2), Line(2, 0)];
    let sector = history(extrusion("new_body", 1, &points, &sides, [q(0), q(1)]));
    for (quarters, power) in [(0, 0), (1, -3), (3, 3)] {
        let motion = Motion::new(quarters, power, [5, -7, 11]);
        let read = PlaneHistory::read(&motion.history(&sector)).unwrap();
        let bound = read.maximum_tolerance_mm() / 10f64.powi(power);
        let material = |along: i64, across: i64| {
            let (p, z) = motion.place([-nano(along), q(2) + nano(across)], &nano(1));
            read.material_at(&p, &z)
        };
        // Lying on the arc for the reader, at 3.58e-6 mm from its saved end.
        assert_eq!(material(1_990, 1_990), None, "{motion:?}");
        let distance = 1.99e-6_f64.hypot(2.98e-6);
        assert!(
            distance > 1.5 * 2.0e-6 && distance < bound,
            "{motion:?}: {bound}"
        );
        assert_eq!(material(2_010, 1_990), Some(false), "{motion:?}");
    }
}
