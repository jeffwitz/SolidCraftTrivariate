//! Offline data only. Adapted from the owner's section_probe.rs (Astra brief).
#![allow(dead_code)]
use solidcraft_trivariate::json::{self, Json};
#[path = "../edge_generality_corpus.rs"]
mod corpus;
pub mod oracle;

struct R(u64);
impl R {
    fn n(&mut self, k: i64) -> i64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) % (k as u64)) as i64
    }
}
pub fn poly(id: &str, v: &[[i64; 2]], cut: Option<i64>) -> String {
    let e: Vec<_> = (0..v.len()).map(|i| format!("\"{id}-e{i}\"")).collect();
    let c = cut.map_or(String::new(), |h| {
        format!(r#""operation_id":"{id}-op","operation":"remove","z_interval_mm":[0,{h}],"#)
    });
    format!(
        r#"{{"id":"{id}",{c}"vertices":{v:?},"entity_ids":[{}]}}"#,
        e.join(",")
    )
}
pub fn circle(id: &str, c: [i64; 2], r: i64, h: i64) -> String {
    let p = [
        (1, 0, 1),
        (1, 1, 1),
        (0, 2, 2),
        (-2, 2, 2),
        (-4, 0, 4),
        (-4, -4, 4),
        (0, -8, 8),
        (8, -8, 8),
        (16, 0, 16),
    ]
    .map(|(x, y, w)| format!("[{},{},{w}]", c[0] * w + r * x, c[1] * w + r * y))
    .join(",");
    format!(
        r#"{{"id":"{id}","operation_id":"{id}-op","operation":"remove","z_interval_mm":[0,{h}],"nurbs_entities":[{{"id":"{id}-c","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{p}]}}]}}"#
    )
}
/// Plates with an nx x ny grid of holes of random kind, size and jitter.
pub fn grid(seed: u64, nx: i64, ny: i64) -> Json {
    let mut r = R(seed);
    let (p, h) = (20, 8);
    let outer = poly(
        "s",
        &[[0, 0], [nx * p, 0], [nx * p, ny * p], [0, ny * p]],
        None,
    );
    let mut ops = vec![];
    for i in 0..nx {
        for j in 0..ny {
            let c = [i * p + 10 + r.n(5) - 2, j * p + 10 + r.n(5) - 2];
            let a = 2 + r.n(5);
            let id = format!("h{i}_{j}");
            ops.push(if r.n(2) == 0 {
                circle(&id, c, a, h)
            } else {
                let b = 2 + r.n(5);
                poly(
                    &id,
                    &[
                        [c[0] - a, c[1] - b],
                        [c[0] + a, c[1] - b],
                        [c[0] + a, c[1] + b],
                        [c[0] - a, c[1] + b],
                    ],
                    Some(h),
                )
            });
        }
    }
    json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"s-op","outer":{outer},"operations":[{}],"height_mm":{h}}}"#, ops.join(","))).unwrap()
}
/// Star-shaped random polygon outline, optional central hole.
pub fn star(seed: u64, n: i64, hole: bool) -> Json {
    let mut r = R(seed);
    let v: Vec<[i64; 2]> = (0..n)
        .map(|k| {
            let t = std::f64::consts::TAU * (k as f64 + (r.n(60) as f64 - 30.) / 100.) / n as f64;
            let q = 25. + r.n(30) as f64;
            [(q * t.cos()).round() as i64, (q * t.sin()).round() as i64]
        })
        .collect();
    let ops = if hole {
        circle("h", [0, 0], 6 + r.n(6), 8)
    } else {
        String::new()
    };
    json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"s-op","outer":{},"operations":[{ops}],"height_mm":8}}"#, poly("s", &v, None))).unwrap()
}
fn num(n: i64) -> Json {
    Json::Number(n.to_string())
}
pub fn fields(j: &mut Json) -> &mut std::collections::BTreeMap<String, Json> {
    let Json::Object(f) = j else { panic!() };
    f
}
pub fn array(j: &mut Json) -> &mut Vec<Json> {
    let Json::Array(a) = j else { panic!() };
    a
}
// Give the small discrete edge corpus unseen *relative* opening positions.
// A pocket contributes its complete cross section, irrespective of depth.
fn edge(seed: u64, i: usize, exposed: bool) -> Json {
    let spec = corpus::spec(i, seed);
    let mut j = corpus::recipe(&spec);
    let mut r = R(seed.wrapping_add(i as u64));
    let scale = if exposed { 1 } else { 32 };
    let mut change = |p: &mut Json, outer: bool| {
        let shift = if exposed || outer {
            [0, 0]
        } else {
            [r.n(15) - 7, r.n(15) - 7]
        };
        let points = if p.field("vertices").is_ok() {
            array(fields(p).get_mut("vertices").unwrap())
        } else {
            let e = &mut array(fields(p).get_mut("nurbs_entities").unwrap())[0];
            array(fields(e).get_mut("controls").unwrap())
        };
        for pt in points {
            let a = array(pt);
            let w = a.get(2).map_or(1, |x| x.number().unwrap());
            for d in 0..2 {
                a[d] = num(scale * a[d].number::<i64>().unwrap() + shift[d] * w)
            }
        }
    };
    change(fields(&mut j).get_mut("outer").unwrap(), true);
    for op in array(fields(&mut j).get_mut("operations").unwrap()) {
        change(op, false);
        fields(op).insert(
            "z_interval_mm".into(),
            Json::Array(vec![num(0), num(spec.height)]),
        );
    }
    j
}
pub fn sections(seed: Option<u64>) -> Vec<(String, Json)> {
    let mut out = vec![];
    let mut rng = R(seed.unwrap_or(0));
    let mut draw = || rng.n(1 << 31) as u64 | ((rng.n(1 << 31) as u64) << 31);
    for (g, s) in [0x1234_5678_9abc_u64, 0x0bad_cafe_2026, 0x77, 0x2026_1222]
        .into_iter()
        .enumerate()
    {
        let key = seed.map_or(s, |_| draw());
        for i in 0..24 {
            out.push((format!("edge/{g}/{i}"), edge(key, i, seed.is_none())));
        }
    }
    for i in 0..12 {
        let key = seed.map_or(1000 + i, |_| draw());
        for (x, y) in [(1, 1), (2, 1), (2, 2), (3, 2), (3, 3), (4, 3)] {
            out.push((format!("grid/{i}/{x}x{y}"), grid(key, x, y)));
        }
    }
    for i in 0..15 {
        let key = seed.map_or(2000 + i, |_| draw());
        for n in [5, 7, 9, 12] {
            for hole in [false, true] {
                out.push((format!("star/{i}/{n}/{hole}"), star(key, n, hole)));
            }
        }
    }
    out
}
pub fn sketch(outer: &str, holes: &[String], height: i64) -> Json {
    json::parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"s-op","outer":{outer},"operations":[{}],"height_mm":{height}}}"#, holes.join(","))).unwrap()
}
pub fn rect(id: &str, x: i64, y: i64, a: i64, b: i64, h: Option<i64>) -> String {
    poly(
        id,
        &[
            [x - a, y - b],
            [x + a, y - b],
            [x + a, y + b],
            [x - a, y + b],
        ],
        h,
    )
}
pub fn disk(a: i64) -> String {
    let mut p = json::parse(&circle("s", [0, 0], a, 1)).unwrap();
    for k in ["operation_id", "operation", "z_interval_mm"] {
        fields(&mut p).remove(k);
    }
    p.to_string()
}
#[derive(Clone, Debug)]
pub struct Profile {
    pub a: i64,
    pub b: i64,
    pub hole: i64,
    pub round: bool,
    pub height: i64,
    pub offset: i64,
    pub quarters: u16,
}
impl Profile {
    pub fn recipe(&self) -> Json {
        let h = self.height;
        let r = self.hole;
        let holes = if r == 0 {
            vec![]
        } else if self.round {
            vec![circle("b", [0, 0], r, h)]
        } else {
            vec![rect("b", 0, 0, r, r, Some(h))]
        };
        sketch(&rect("s", 0, 0, self.a, self.b, None), &holes, h)
    }
    pub fn area(&self) -> f64 {
        (4 * self.a * self.b) as f64
            - if self.round { std::f64::consts::PI } else { 4. } * (self.hole * self.hole) as f64
    }
}
pub fn profiles(seed: u64) -> Vec<Profile> {
    let mut r = R(seed);
    (0..50)
        .map(|i| Profile {
            a: 6 + r.n(9),
            b: 6 + r.n(9),
            hole: if i % 3 == 0 { 0 } else { 1 + r.n(3) },
            round: i % 3 == 2,
            height: 5 + r.n(19),
            offset: 18 + r.n(17),
            quarters: 1 + r.n(4) as u16,
        })
        .collect()
}
// Length, radius, turn in quarter turns, signed local normal axis (1=X,2=Y).
pub type Elbow = (i64, i64, i64, i64);
pub fn paths(seed: u64, wide: bool) -> Vec<(Profile, Vec<Elbow>)> {
    let mut r = R(seed);
    let mut out = vec![];
    for (i, p) in profiles(seed).into_iter().enumerate() {
        let mut chain = vec![];
        let spatial = i % 2 == 1;
        let count = if spatial { 2 + r.n(5) } else { 1 + r.n(6) };
        for k in 0..count {
            let d = if spatial && k % 2 == 1 { 2 } else { 1 };
            let side = if d == 1 { p.a } else { p.b };
            let radius = if wide { 2 * side } else { (5 * side + 3) / 4 };
            let sign = if (if spatial { k / 2 } else { k }) % 2 == 0 {
                1
            } else {
                -1
            };
            chain.push((30 + r.n(31), radius + r.n(8), 1, d * sign));
        }
        out.push((p, chain));
    }
    out
}
// One ring per pitch slot. Reference areas include the independently
// evolving semiaxes, not the control-point bounding boxes.
pub struct Loft {
    pub sections: Vec<(i64, Json)>,
    pub volume: f64,
}
pub fn lofts(seed: u64, strong: bool) -> Vec<Loft> {
    let mut r = R(seed);
    let mut out = vec![];
    for i in 0..50 {
        let (nx, ny) = [(1, 1), (2, 1), (2, 2), (3, 2), (3, 3)][i % 5];
        let mut holes = [vec![], vec![]];
        let mut area = [(40000 * nx * ny) as f64; 3];
        for x in 0..nx {
            for y in 0..ny {
                let id = format!("h{x}_{y}");
                let a = 20 + r.n(5) * 10;
                let round = r.n(2) == 0;
                let b = if round { a } else { 20 + r.n(5) * 10 };
                let cx = x * 200 + 100 + r.n(41) - 20;
                let cy = y * 200 + 100 + r.n(41) - 20;
                let m = if strong { 5 } else { 2 };
                let u = a * (10 + r.n(2 * m + 1) - m) / 10;
                let v = if round {
                    u
                } else {
                    b * (10 + r.n(2 * m + 1) - m) / 10
                };
                for (j, (x, y, a, b)) in [(cx, cy, a, b), (cx + r.n(7) - 3, cy + r.n(7) - 3, u, v)]
                    .into_iter()
                    .enumerate()
                {
                    holes[j].push(if round {
                        circle(&id, [x, y], a, 80)
                    } else {
                        rect(&id, x, y, a, b, Some(80))
                    });
                }
                for (j, s) in area.iter_mut().enumerate() {
                    let t = j as f64 / 2.;
                    let interp = |a: i64, u: i64| a as f64 + t * (u - a) as f64;
                    *s -=
                        if round { std::f64::consts::PI } else { 4. } * interp(a, u) * interp(b, v);
                }
            }
        }
        let outer = rect("s", nx * 100, ny * 100, nx * 100, ny * 100, None);
        out.push(Loft {
            sections: vec![
                (0, sketch(&outer, &holes[0], 80)),
                (80, sketch(&outer, &holes[1], 80)),
            ],
            volume: 80. * (area[0] + 4. * area[1] + area[2]) / 6.,
        });
    }
    out
}
pub fn named_lofts() -> Vec<Vec<(i64, Json)>> {
    let mut out = vec![];
    for hole in [false, true] {
        let make = |a: i64, b: i64, c: i64, round: bool| {
            let outer = if round {
                disk(a)
            } else {
                rect("s", c, 0, a, b, None)
            };
            let inner = if !hole {
                vec![]
            } else {
                vec![circle("h", [c, 0], a / 4, 10)]
            };
            sketch(&outer, &inner, 10)
        };
        let square = make(12, 12, 0, false);
        let disk = make(12, 12, 0, true);
        for (a, b) in [
            (square.clone(), make(16, 16, 0, false)),
            (square.clone(), make(12, 12, 3, false)),
            (disk.clone(), make(8, 8, 0, true)),
            (square, disk.clone()),
            (disk, make(16, 12, 0, false)),
        ] {
            out.push(vec![(0, a), (10, b)]);
        }
    }
    out
}
