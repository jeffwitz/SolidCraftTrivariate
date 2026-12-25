//! Original regression and a circular-segment volume oracle, independent of the planner.
#[path = "references/stations/mod.rs"]
mod data;
use data::oracle::checked_moments;
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::quality::refined_section,
};
use std::f64::consts::PI;

fn num(p: &Json) -> i64 {
    p.number().unwrap()
}
fn contour(id: &str, p: &Json, turn: bool) -> String {
    let entities: Vec<_> = p
        .items()
        .unwrap()
        .iter()
        .enumerate()
        .map(|(i, arc)| {
            let pts: Vec<_> = arc
                .items()
                .unwrap()
                .iter()
                .map(|q| {
                    let [x, y, w] = q.items().unwrap() else {
                        panic!()
                    };
                    let (x, y, w) = (num(x), num(y), num(w));
                    if turn {
                        [-2 * y + 13 * w, 2 * x - 5 * w, w]
                    } else {
                        [x, y, w]
                    }
                })
                .collect();
            let k = pts.len();
            let knots: Vec<_> = (0..2 * k).map(|j| j / k).collect();
            format!(
                r#"{{"id":"{id}-{i}","degree":{},"knots":{knots:?},"controls":{pts:?}}}"#,
                k - 1
            )
        })
        .collect();
    format!(r#""id":"{id}","nurbs_entities":[{}]"#, entities.join(","))
}

fn check(row: &Json, top: bool, turn: bool) {
    let name = row.field("name").unwrap().text().unwrap();
    let outer = contour(
        "o",
        row.field(if top { "high" } else { "low" }).unwrap(),
        turn,
    );
    let scale = if turn { 2 } else { 1 };
    let height = 8 * scale;
    let ops = if top {
        String::new()
    } else {
        let hole = contour("i", row.field("hole").unwrap(), turn);
        format!(
            r#"{{"operation_id":"b","operation":"remove","z_interval_mm":[0,{height}],{hole}}}"#
        )
    };
    let recipe=parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"a","height_mm":{height},"outer":{{{outer}}},"operations":[{ops}]}}"#)).unwrap();
    let out =
        refined_section(&recipe).unwrap_or_else(|e| panic!("{name} top={top} turn={turn}: {e:?}"));
    out.body.validate_structure().unwrap();
    out.body.validate_interface_orientation().unwrap();
    let vals: Vec<_> = row
        .field("dimensions")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|n| num(n) as f64)
        .collect();
    let &[l, d, a, b, c, e, x, y, r] = vals.as_slice() else {
        panic!()
    };
    let t = (a - x) / r;
    let segment = r * r * (t.acos() - t * (1. - t * t).sqrt());
    let pad = (b - a) * (e - c);
    let area = if top {
        pad - segment
    } else {
        l * d - pad - PI * r * r + segment
    };
    let volume = checked_moments(&out.body, true, |[u, v, z]| {
        let (u, v) = if turn {
            ((v + 5.) / 2., (13. - u) / 2.)
        } else {
            (u, v)
        };
        (0.0..l).contains(&u)
            && (0.0..d).contains(&v)
            && ((a..b).contains(&u) && (c..e).contains(&v)) == top
            && (u - x).hypot(v - y) > r
            && z > 0.
            && z < height as f64
    })
    .unwrap()[0];
    let expected = area * height as f64 * (scale * scale) as f64;
    assert!(
        (volume / expected - 1.).abs() < 1e-8,
        "{name}: {volume} vs {expected}"
    );
}

#[test]
fn crossing_cells() {
    let rows = include_str!("regressions/concave_cells.jsonl");
    assert_eq!(rows.lines().count(), 22);
    for line in rows.lines() {
        let row = parse(line).unwrap();
        for top in [true, false] {
            for turn in [false, true] {
                check(&row, top, turn);
            }
        }
    }
}
fn corner(w: i64, h: i64, r: i64, turn: bool, cusp: bool) -> Json {
    let points = [[r, 0, 1], [w, 0, 1], [w, h, 1], [0, h, 1], [0, r, 1]];
    let mut chains: Vec<Vec<_>> = points.windows(2).map(|p| p.to_vec()).collect();
    let control = if cusp { [0, 2 * r, 1] } else { [r, r, 1] };
    chains.push(vec![[0, r, 1], control, [2 * r, 0, 2]]);
    let outline = contour("o", &parse(&format!("{chains:?}")).unwrap(), turn);
    let z = if turn { 16 } else { 8 };
    parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"a","height_mm":{z},"outer":{{{outline}}},"operations":[]}}"#)).unwrap()
}

#[test]
fn concave_corner() {
    let mut seed = 0xa012_2026_1224u64;
    let mut next = |size| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % size
    };
    for n in 0..=50 {
        let r = 2 + next(9);
        let (w, h, r) = if n == 0 {
            (18, 9, 4)
        } else {
            (3 * r + next(2 * r + 1), 2 * r + next(2 * r + 1), r)
        };
        for turn in [false, true] {
            let j = corner(w, h, r, turn, false);
            let plan = refined_section(&j).unwrap_or_else(|e| panic!("{w} {h} {r} {turn}: {e:?}"));
            let m = checked_moments(&plan.body, true, |_| true).unwrap();
            let expected =
                ((w * h) as f64 - PI * (r * r) as f64 / 4.) * if turn { 64. } else { 8. };
            assert!((m[0] / expected - 1.).abs() < 1e-8);
        }
    }
}

#[test]
fn returning_tangent_is_not_a_corner() {
    for turn in [false, true] {
        let bad = corner(18, 9, 4, turn, true);
        let original = bad.to_string();
        assert!(refined_section(&bad).is_err());
        assert_eq!(bad.to_string(), original);
    }
}
