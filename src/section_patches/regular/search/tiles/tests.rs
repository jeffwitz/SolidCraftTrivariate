use super::*;
use crate::{
    constraint_system::Ratio as R,
    curved_skeleton::{Loop, Span},
};

fn q(x: i64) -> Q {
    Q::from_integer(x.into())
}

fn convex(a: i64, b: i64, h: i64, scale: i64, turn: usize, shift: [i64; 2]) -> Sketch {
    let v = [[-2 * a, 0], [-a, -b], [a, -b], [2 * a, 0], [a, b], [-a, b]].map(|[mut x, mut y]| {
        for _ in 0..turn {
            (x, y) = (-y, x);
        }
        [q(scale * x + shift[0]), q(scale * y + shift[1]), Q::one()]
    });
    let spans = (0..v.len())
        .map(|i| Span {
            entity_id: format!("side{i}"),
            source: None,
            controls: vec![v[i].clone(), v[(i + 1) % v.len()].clone()],
            exact_line: true,
            corner_profile: false,
        })
        .collect();
    Sketch {
        base_operation_id: "blank".into(),
        outer: Loop {
            recipe_id: "blank".into(),
            spans,
        },
        operations: vec![],
        height: q(scale * h),
    }
}

// For these straight convex outlines every patch side is a segment.
// Sum the projected oriented areas and check the exact vertical extent.
#[test]
fn paired_and_unpaired_regions_cover_the_section() {
    let mut state = 0x5EED480_u32;
    let mut draw = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        ((state >> 16) % 11) as i64
    };
    for _ in 0..50 {
        let (a, b, h) = (13 + draw(), 15 + draw(), 8 + draw());
        for (scale, turn, shift) in [(1, 0, [0, 0]), (2, 1, [-31, 18]), (3, 3, [22, -43])] {
            let input = convex(a, b, h, scale, turn, shift);
            let (contours, rev) = super::super::super::sections(&input).unwrap();
            for biased in [false, true] {
                let arrangement = tiled(&contours, &rev, biased, Stations::BisectCurves).unwrap();
                let dual = faces::arrangement(&arrangement.contours, &arrangement.cuts);
                let regions = material(&dual, &rev).unwrap();
                assert!(regions
                    .iter()
                    .all(|face| (3..=4).contains(&face.sides.len())));
                let mut area = Q::zero();
                for face in regions {
                    for (edge, _) in face.sides {
                        area += planar::cross2(&affine(&edge[0]), &affine(edge.last().unwrap()));
                    }
                }
                assert_eq!(area, q(12 * a * b * scale * scale));
            }
            let section = quality::additional_cuts::<i128>(&input, false)
                .unwrap_or_else(|| panic!("a={a} b={b} h={h} turn={turn}"));
            section.body.validate_structure().unwrap();
            section.body.validate_interface_orientation().unwrap();
            let (z, o) = (R::zero(), R::one());
            let mut twice = Q::zero();
            for p in &section.body.parents {
                // A chart side may contain several input lines. Integrate each
                // straight segment, including every knot on the boundary.
                for cell in p.extract_bezier().unwrap() {
                    let [[u0, u1], [v0, v1], [w0, _]] = cell.domain;
                    if w0 != z {
                        continue;
                    }
                    let v = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]].map(|[u, v]| {
                        let [x, y, a] = p.evaluate([u, v, z]).unwrap().point;
                        let top = p.evaluate([u, v, o]).unwrap().point;
                        assert!(a.is_zero());
                        assert_eq!(top, [x.clone(), y.clone(), input.height.clone()]);
                        [x, y]
                    });
                    for i in 0..v.len() {
                        twice += planar::cross2(&v[i], &v[(i + 1) % v.len()]);
                    }
                }
            }
            assert_eq!(
                twice,
                q(12 * a * b * scale * scale),
                "a={a} b={b} h={h} turn={turn}"
            );
        }
    }
}

#[test]
fn outline_work_budget_refuses_without_editing_input() {
    let s = convex(7, 6, 5, 1, 0, [0, 0]);
    let (a, _) = super::super::super::sections(&s).unwrap();
    let mut loops = vec![a[0].clone(); VERTEX_BUDGET];
    let original = loops.clone();
    assert!(outline(&mut loops, Stations::BisectCurves).is_err());
    assert_eq!(original, loops);
    let mut empty = vec![];
    assert!(outline(&mut empty, Stations::BisectCurves).is_err());
}

// The new proposal can omit a purely artificial station. It must not
// trim a source interval, move a control or change the original trial.
#[test]
fn short_arcs_retain_their_clocks_without_losing_the_bisected_trial() {
    for k in 0..50 {
        for (size, turn, shift) in [(1, 0, [0, 0]), (2, 1, [-31, 18]), (3, 3, [22, -43])] {
            let input = convex(5 + k % 5, 6 + k % 7, 3 + k % 3, size, turn, shift);
            let (mut original, _) = super::super::super::sections(&input).unwrap();
            let saved = original.clone();
            assert!(outline(&mut original, Stations::KeepShort).is_err());
            assert_eq!(saved, original);
            // The first endpoint of the next opposite straight side
            // defines a non-collinear interior control in every frame.
            let middle = original[0].pieces[2].controls[0].clone();
            original[0].pieces[0].controls.insert(1, middle);
            let mut bisected = original.clone();
            let mut kept = original.clone();
            outline(&mut bisected, Stations::BisectCurves).unwrap();
            outline(&mut kept, Stations::KeepShort).unwrap();
            assert_eq!(kept, original);
            assert_eq!(bisected[0].pieces.len(), original[0].pieces.len() + 1);
            let (a, b) = (&bisected[0].pieces[0], &bisected[0].pieces[1]);
            assert_eq!(a.controls.first(), original[0].pieces[0].controls.first());
            assert_eq!(a.controls.last(), b.controls.first());
            assert_eq!(b.controls.last(), original[0].pieces[0].controls.last());
        }
    }
}
