use super::parse;
use solidcraft_trivariate::{
    nurbs_body::WideNurbsBody,
    section_patches::solidcraft_columns::{Construction, FinishRoute},
};
use std::f64::consts::PI;

#[path = "../references/multiblock_volume.rs"]
mod reference;

// The projected charts store C0 Bezier strips. Read their original control
// nets in the independent volume oracle without using the kernel extractor.
fn measured(body: &WideNurbsBody) -> f64 {
    let mut blocks = Vec::new();
    for p in &body.parents {
        let d = p.degrees;
        let s = p.shape;
        for k in 0..3 {
            let internal = &p.knots[k][d[k] + 1..s[k]];
            assert!(internal
                .chunk_by(|x, y| x == y)
                .all(|row| row.len() == d[k]));
        }
        for u in (0..s[0] - 1).step_by(d[0]) {
            for v in (0..s[1] - 1).step_by(d[1]) {
                for w in (0..s[2] - 1).step_by(d[2]) {
                    let mut h = Vec::new();
                    for i in u..=u + d[0] {
                        for j in v..=v + d[1] {
                            for k in w..=w + d[2] {
                                h.push(p.controls[(i * s[1] + j) * s[2] + k]);
                            }
                        }
                    }
                    blocks.push(format!(r#"{{"degrees":{d:?},"controls":{h:?}}}"#));
                }
            }
        }
    }
    let input = parse(&format!(r#"{{"blocks":[{}]}}"#, blocks.join(","))).unwrap();
    let (volume, min) = reference::integrate(&input, 14);
    assert!(min > 0.);
    volume
}

struct Bores {
    origin: [i64; 3],
    size: [i64; 3],
    axes: [usize; 3],
    radius: i64,
    cut: i64,
    edges: usize,
    outer: bool,
    round: bool,
}

impl Bores {
    fn build(&self) -> String {
        self.history(&[])
    }

    fn history(&self, sequence: &[(usize, bool, i64)]) -> String {
        let [x, y, z] = self.origin;
        let [l, w, h] = self.size;
        let center = [x + l / 2, y + w / 2, z + h / 2];
        let [cx, cy, cz] = center;
        let [i, j, k] = self.axes;
        let map = |a: [i64; 3]| {
            let mut p = [0; 3];
            (p[i], p[j], p[k]) = (a[0], a[1], a[2]);
            p
        };
        let [length, width, height] = map(self.size);
        let mut f = vec![format!(
            r#"{{"body_names":["Body1"],"corner":{:?},"height":"{height}","id":1,"length":"{length}","width":"{width}","name":"F1","operation":"new_body","param_names":["d1","d2","d3"],"suppressed":false,"type":"box"}}"#,
            map(self.origin)
        )];
        let r = self.radius;
        for a in 1..=2 {
            let mut vec = [0; 3];
            vec[a] = 1;
            let mut base = center;
            base[a] = self.origin[a];
            let id = a + 1;
            let dims = if a == 1 { ["d4", "d5"] } else { ["d6", "d7"] };
            f.push(format!(r#"{{"id":{id},"name":"F{id}","type":"cylinder","operation":"cut","param_names":{dims:?},"suppressed":false,"body_names":["Body1"],"axis":{:?},"base":{:?},"height":"{}","radius":"{r}"}}"#,map(vec),map(base),self.size[a]));
        }
        let mut names = vec![];
        let mut witnesses = vec![];
        for a in 0..self.edges {
            let name = |q: usize, sign: bool| {
                format!("F1:{}{}", if sign { '+' } else { '-' }, ["x", "y", "z"][q])
            };
            if self.outer {
                names.push(format!("{}|{}", name(j, a & 1 != 0), name(k, a & 2 != 0)));
                witnesses.push(map([
                    cx,
                    y + (a as i64 & 1) * w,
                    z + ((a as i64 >> 1) & 1) * h,
                ]));
            } else {
                let b = if a < 2 { j } else { k };
                let label = name(b, a & 1 != 0);
                names.push(format!("{label}|F{}:side#[{label}]", 2 + a / 2));
                let (y0, z0) = if a < 2 {
                    (y + w * (a as i64 & 1), cz)
                } else {
                    (cy, z + h * (a as i64 & 1))
                };
                witnesses.push(map([cx + r, y0, z0]));
            }
        }
        let mut add = |round: bool, d: i64, names: &[String], witnesses: &[[i64; 3]]| {
            let (kind, key) = if round {
                ("fillet", "radius")
            } else {
                ("chamfer", "distance")
            };
            let id = f.len() + 1;
            f.push(format!(r#"{{"id":{id},"name":"Finish{id}","param_names":["d{}"],"suppressed":false,"body":"Body1","edge_names":{names:?},"edges":{witnesses:?},"type":"{kind}","{key}":"{d} mm","overflow":"keep_edges","turn":"auto"}}"#,id+4));
        };
        if sequence.is_empty() {
            add(self.round, self.cut, &names, &witnesses);
        } else {
            for &(edge, round, d) in sequence {
                add(round, d, &names[edge..=edge], &witnesses[edge..=edge]);
            }
        }
        let commands = f
            .iter()
            .map(|v| format!(r#"{{"command":"timeline.add","params":{{"feature":{v}}}}}"#))
            .collect::<Vec<_>>()
            .join(",");
        format!(
            r#"{{"omitted":[],"script":{{"commands":[{commands}]}},"steps":{}}}"#,
            f.len()
        )
    }

    fn expected(&self) -> f64 {
        let [l, w, h] = self.size.map(|x| x as f64);
        let (r, d) = (self.radius as f64, self.cut as f64);
        // Steinmetz overlap and integral of the radial setback squared.
        let raw = l * w * h - PI * r * r * (w + h) + 16. * r.powi(3) / 3.;
        raw - self.edges as f64 * self.removed(self.round, d)
    }

    fn removed(&self, round: bool, d: f64) -> f64 {
        let l = self.size[0] as f64;
        let r = self.radius as f64;
        let (first, second) = if round {
            (1. - PI / 4., 5. / 3. - PI / 2.)
        } else {
            (0.5, 1. / 3.)
        };
        if self.outer {
            l * d * d * first
        } else {
            PI * (2. * r * d * d * first + d.powi(3) * second)
        }
    }
}
#[test]
fn seeded_profiles_use_the_same_guides_on_both_sides_of_an_entry() {
    let mut seed = 0x5a5f_a015_u32;
    let mut next = |n: i64| {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        i64::from(seed >> 8) % n
    };
    for n in 0..50usize {
        let scale = 1 + next(4);
        let mut axes = [0, 1, 2];
        axes.rotate_left(n % 3);
        if n & 2 != 0 {
            axes.swap(0, 2);
        }
        let p = Bores {
            origin: std::array::from_fn(|_| next(801) - 400),
            size: std::array::from_fn(|_| (44 + 2 * next(14)) * scale),
            axes,
            radius: (4 + next(4)) * scale,
            cut: (1 + next(2)) * scale,
            edges: 1 + n % 4,
            outer: n & 4 != 0,
            round: n & 8 != 0,
        };
        let request = p.build();
        let c = Construction::plan(&parse(&request).unwrap())
            .unwrap_or_else(|e| panic!("{n} {e:?} {request}"));
        let shaped = c.place().unwrap();
        assert_eq!(shaped.route, FinishRoute::Layers);
        shaped.body.validate_structure().unwrap();
        shaped.body.validate_interface_orientation().unwrap();
        let expected = p.expected();
        let got = measured(&shaped.body);
        assert!(
            (got - expected).abs() < 2e-10 * expected,
            "{n} expected {expected}, got {got}"
        );
    }
}

#[test]
fn rejected_transport_does_not_change_the_source() {
    let base = Bores {
        origin: [0; 3],
        size: [64, 50, 42],
        axes: [0, 1, 2],
        radius: 5,
        cut: 1,
        edges: 2,
        outer: false,
        round: true,
    }
    .build();
    for invalid in [
        base.replace("F2:side", "F3:side"),
        base.replace("[37, 0, 21]", "[40, 0, 21]"),
        base.replace("1 mm", "24 mm"),
    ] {
        assert_ne!(invalid, base);
        let v = parse(&invalid).unwrap();
        let before = v.to_string();
        assert!(Construction::plan(&v).is_err());
        assert_eq!(v.to_string(), before);
    }
}

#[test]
fn crossed_blind_floors_and_passage_into_a_through_void() {
    for (raw, volume) in [
        (
            include_str!("../regressions/edge_layers/crossing_blind_finished.export.json"),
            62416.306848628,
        ),
        (
            include_str!("../regressions/edge_layers/crossing_hidden_finished.export.json"),
            59537.20363998,
        ),
        (
            include_str!("../regressions/edge_layers/crossing_coincident_pole.export.json"),
            60011.532970636,
        ),
    ] {
        let input = parse(raw).unwrap();
        let p = Construction::plan(&input).unwrap();
        let (_, bound) = p.description();
        assert!(bound.is_some());
        let placed = p.place().unwrap();
        assert_eq!(placed.route, FinishRoute::Layers);
        placed.body.validate_interface_orientation().unwrap();
        placed.body.validate_structure().unwrap();
        let v = measured(&placed.body);
        assert!((v - volume).abs() < volume * 2e-8, "{v} vs {volume}");
    }
}

#[test]
fn shared_pole_is_distinct_from_external_tangency() {
    let src = include_str!("../regressions/h_croises.export.json");
    // Previously grouped with exterior tangencies in tool_intake. The two
    // walls open to the same side of this pole. Integrate their overlap in
    // transverse slices, with x=10t²-4 to remove the square root at -4.
    let f = |i: usize| {
        let t = i as f64 / 4096.;
        let x = 10. * t * t - 4.;
        80. * t * (6. - x) * ((6. + x) * (4. + x)).sqrt()
    };
    let overlap = (0..=4096)
        .map(|i| {
            f(i) * if i == 0 || i == 4096 {
                1.
            } else if i % 2 == 0 {
                2.
            } else {
                4.
            }
        })
        .sum::<f64>()
        / (3. * 4096.);
    let volume = 60. * 40. * 30. - PI * (6. * 6. * 40. + 5. * 5. * 30.) + overlap;
    for x in ["31.0", "29.0"] {
        let text = src.replace("[30.0,20.0,0.0]", &format!("[{x},20.0,0.0]"));
        let p = Construction::plan(&parse(&text).unwrap()).unwrap();
        let body = p.build().unwrap();
        body.validate_interface_orientation().unwrap();
        let v = measured(&body);
        assert!((v - volume).abs() < 2e-7 * volume, "{x} {v} vs {volume}");
    }
}

fn check_labels(p: &Bores, body: &WideNurbsBody, edits: &[(usize, bool, i64)]) {
    // Surface lineage must follow the support, even when two opposite
    // sides use different treatments. A nearest-centroid rule cannot
    // distinguish the different entry directions in this test.
    let mut counted = vec![0; edits.len()];
    let reach = 3 * edits.iter().map(|edit| edit.2).max().unwrap();
    for b in &body.boundary_regions {
        if b.lineage.field("role").and_then(|v| v.text()) != Ok("edge_finish") {
            continue;
        }
        let op = b.lineage.field("operation_id").unwrap().text().unwrap();
        let k = (0..edits.len())
            .position(|i| format!("feature-{}", i + 4) == op)
            .expect("unknown finish");
        counted[k] += 1;
        let edge = edits[k].0;
        let parent = body
            .parents
            .iter()
            .find(|q| q.id == b.region.parent_id)
            .unwrap();
        for axis in [1, 2] {
            if !p.outer && axis != 1 + edge / 2 {
                continue;
            }
            let high = if p.outer {
                (edge >> (axis - 1)) & 1 != 0
            } else {
                edge & 1 != 0
            };
            let side = p.origin[axis] + if high { p.size[axis] } else { 0 };
            for h in &parent.controls {
                let dist = (h[p.axes[axis]] - i128::from(side) * h[3]).abs();
                assert!(dist <= i128::from(reach) * h[3], "{op} on wrong side");
            }
        }
    }
    assert!(counted.iter().all(|n| *n > 0));
}

#[test]
fn seeded_distinct_treatments_keep_every_selected_owner() {
    let mut seed = 0x9d94_78e2_u32;
    let mut draw = |n: i64| {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        i64::from(seed >> 8) % n
    };
    for trial in 0..50usize {
        let scale = 1 + draw(5);
        let mut axes = [0, 1, 2];
        axes.rotate_left(trial % 3);
        if trial & 1 != 0 {
            axes.swap(0, 2);
        }
        let p = Bores {
            origin: std::array::from_fn(|_| draw(1401) - 700),
            size: std::array::from_fn(|_| (44 + 2 * draw(12)) * scale),
            axes,
            radius: (4 + draw(4)) * scale,
            cut: scale,
            edges: 4,
            outer: trial & 2 != 0,
            round: false,
        };
        let mut order = [0, 1, 2, 3];
        for j in 1..4 {
            order.swap(j, draw((j + 1) as i64) as usize);
        }
        let edits = order
            .iter()
            .take(2 + trial % 3)
            .enumerate()
            .map(|(i, &edge)| (edge, (i + trial) % 2 == 0, (1 + (i % 2) as i64) * scale))
            .collect::<Vec<_>>();
        let design = parse(&p.history(&edits)).unwrap();
        let before = design.to_string();
        let built = Construction::plan(&design)
            .map_err(String::from)
            .and_then(|job| job.place())
            .unwrap_or_else(|e| panic!("{trial}: {e:?} {before}"));
        assert_eq!(design.to_string(), before);
        assert_eq!(built.route, FinishRoute::Layers);
        check_labels(&p, &built.body, &edits);
        let initial = p.expected() + 4. * p.removed(false, scale as f64);
        let expected = initial
            - edits
                .iter()
                .map(|&(_, round, d)| p.removed(round, d as f64))
                .sum::<f64>();
        let got = measured(&built.body);
        assert!(
            (got - expected).abs() < 2e-10 * expected,
            "{trial}: {got} != {expected}"
        );
    }
}

#[test]
fn duplicate_or_oversize_later_support_is_an_atomic_refusal() {
    let p = Bores {
        origin: [0; 3],
        size: [64, 50, 42],
        axes: [0, 1, 2],
        radius: 5,
        cut: 1,
        edges: 4,
        outer: false,
        round: false,
    };
    for later in [(0, false, 2), (2, false, 12)] {
        let design = parse(&p.history(&[(0, true, 1), later])).unwrap();
        let before = design.to_string();
        assert!(Construction::plan(&design).is_err());
        assert_eq!(design.to_string(), before);
    }
}
