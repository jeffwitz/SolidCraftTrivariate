//! Independent checks on the actual standalone cubic volume.
use super::*;
use solidcraft_trivariate::section_patches::mixed_sweep::direct::Plan;

fn coord(h: &H, v: &[Q; 3]) -> Q {
    (0..3).map(|k| &h[k] * &v[k]).sum::<Q>() / &h[3]
}
fn segment(a: &H, b: &H, p: &H, v: &[Q; 3]) -> Q {
    let l = coord(a, v);
    let r = coord(b, v);
    (coord(p, v) - &l) / (r - l)
}

// A change of transverse speed cannot move a sweep plane or either
// of the bounding rails. Check the ordinates of all control rows, not
// only the eight vertices. Positive weights preserve the ordering.
fn rails(old: &[H], new: &[H], frame: &PocketFrame) {
    for k in 0..64 {
        assert_eq!(coord(&old[k], &frame.x_axis), coord(&new[k], &frame.x_axis));
    }
    for (stride, axis) in [(4, &frame.y_axis), (1, &frame.normal)] {
        for k in (0..64).filter(|i| i / stride % 4 == 0) {
            let read = |net: &[H]| [0, 1, 2, 3].map(|i| coord(&net[k + i * stride], axis));
            let (a, b) = (read(old), read(new));
            if a != b {
                assert_eq!(a[0], b[0]);
                assert_eq!(a[3], b[3]);
                assert!(b.windows(2).all(|p| p[1] > p[0]));
            }
        }
    }
}

// Work backwards from an interior point. Recover the old height and depth
// parameters from the actual endpoints of the input ruling. The fillet
// changes its other coordinates on the outer strips, whose nonlinear
// fibres keep their old parameter. Check all three physical coordinates.
fn compare(old: &Spline, new: &Spline, frame: &PocketFrame) {
    assert_eq!(old.c0_dimension, new.c0_dimension);
    assert_eq!(old.elements.len(), new.elements.len());
    assert_eq!(old.faces.len(), new.faces.len());
    for (a, b) in old.elements.iter().zip(&new.elements) {
        assert_eq!((a.parent, a.kind, &a.window), (b.parent, b.kind, &b.window));
        compare_element(a, b, old, new, frame);
    }
    for (a, b) in old.faces.iter().zip(&new.faces) {
        assert_eq!((a.pair, a.axis), (b.pair, b.axis));
    }
}

fn compare_element(
    a: &solidcraft_trivariate::section_patches::mixed_sweep::post::Element,
    b: &solidcraft_trivariate::section_patches::mixed_sweep::post::Element,
    old: &Spline,
    new: &Spline,
    frame: &PocketFrame,
) {
    let (x, y, z) = (q(3) / q(5), q(2) / q(7), q(1) / q(3));
    let p = old.bernstein(a);
    let r = new.bernstein(b);
    if p == r {
        return;
    }
    assert_eq!(a.kind, Kind::Hex);
    rails(&p, &r, frame);
    let at = |s: &Q, t: &Q| direct(&p, a.kind, &x, s, t);
    let v = direct(&r, b.kind, &x, &y, &z);
    let h = segment(&at(&q(0), &z), &at(&q(1), &z), &v, &frame.y_axis);
    let mut found = false;
    for i in [h, y.clone()] {
        let d = segment(&at(&i, &q(0)), &at(&i, &q(1)), &v, &frame.normal);
        for j in [d, z.clone()] {
            if i <= q(0) || i >= q(1) || j <= q(0) || j >= q(1) {
                continue;
            }
            let u = at(&i, &j);
            if (0..3).all(|k| &v[k] * &u[3] == &u[k] * &v[3]) {
                found = true;
                break;
            }
        }
        if found {
            break;
        }
    }
    assert!(found, "non-coincident interior in parent {}", a.parent);
}

fn counts(s: &Spline) -> [usize; 3] {
    let mut out = [0; 3];
    for f in &s.faces {
        let [a, b] = f.pair.map(|i| &s.elements[i]);
        if a.parent != b.parent {
            out[f.order] += 1;
        }
    }
    out
}
fn evaluate(p: &Plan, frame: &PocketFrame) -> ([usize; 3], [usize; 3]) {
    let old = p.prepare(4096).unwrap().extract().unwrap();
    let s = p.compatible(4096).unwrap();
    check_columns(&s);
    assert!(s.controls.iter().all(|h| h[3] > q(0)));
    for row in &s.rows {
        assert!(row.iter().all(|(_, w)| w > &q(0)));
        assert_eq!(row.iter().map(|(_, w)| w).sum::<Q>(), q(1));
    }
    compare(&old, &s, frame);
    let (a, b) = (counts(&old), counts(&s));
    eprintln!(
        "lines {a:?} -> {b:?} controls {} -> {}",
        old.controls.len(),
        s.controls.len()
    );
    assert!(a[0] >= b[0]);
    (a, b)
}
fn named(p: Plan, frame: &PocketFrame) {
    let (a, b) = evaluate(&p, frame);
    assert!(b[0] < a[0] && b[2] >= a[2]);
    assert!(matches!(
        p.compatible(p.cells.len() - 1),
        Err("post_cell_budget")
    ));
}

#[test]
fn crossings() {
    let doc = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let req = request(doc.field("side").unwrap().clone(), -25, 40);
    for r in [None, Some(q(2))] {
        named(plan(base, &req, r).unwrap(), &req.frame);
    }
}
#[test]
fn circular() {
    for turn in [false, true] {
        let (base, req, _) = fixture(1, 2, turn, 31, true);
        named(plan(&base, &req, None).unwrap(), &req.frame);
    }
}
fn pairs(mut seed: u32, n: i64, held: bool) {
    let mut totals = [[0; 3]; 2];
    for i in 0..n {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let scale = 1 + i % 3;
        let shift = if held { 29 - 7 * i } else { i * 3 - 41 };
        let (base, req, _) = fixture(seed, scale, i % 2 == 0, shift, false);
        for r in [None, Some(q(scale))] {
            let p = plan(&base, &req, r).unwrap();
            let (a, b) = evaluate(&p, &req.frame);
            for k in 0..3 {
                totals[0][k] += a[k];
                totals[1][k] += b[k];
            }
        }
    }
    eprintln!(
        "compatible lines total for {} bodies, held={held} {totals:?}",
        n * 2
    );
}
#[test]
#[ignore = "T3 compatible lines"]
fn development() {
    pairs(0x9322_d107, 50, false)
}
#[test]
#[ignore = "reserved compatible lines"]
fn reserved() {
    pairs(0x482fed13, 10, true)
}

#[test]
fn broken_inputs() {
    let (b, r, _) = fixture(517, 1, true, 12, false);
    let mut p = plan(&b, &r, Some(q(1))).unwrap();
    let i = p.cells.iter().position(|c| c.weights.len() == 48).unwrap();
    p.cells[i].weights[0] += q(1);
    let before = format!("{:?}", p.cells);
    assert!(matches!(p.global(4096), Err("post_gauge")));
    assert!(matches!(p.compatible(4096), Err("post_gauge")));
    assert_eq!(before, format!("{:?}", p.cells));
    p.cells[i].weights[0] -= q(1);
    p.joins[0].axis = 3;
    assert!(matches!(p.global(4096), Err("post_incidence")));
    assert!(matches!(p.compatible(4096), Err("post_incidence")));
}

#[path = "global_lines.rs"]
mod global;
