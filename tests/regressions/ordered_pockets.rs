//! Independent section integration of the union of the authored cutters.
//! No production cells are used for the expected material volume or moments.
use super::*;
use solidcraft_trivariate::{
    oblique_pockets::{certify_oblique_pockets, Source},
    step_boundary::export_step,
};
use std::{collections::BTreeMap, process::Command};
fn obj(j: &mut Json) -> &mut BTreeMap<String, Json> {
    let Json::Object(o) = j else { panic!() };
    o
}
fn field<'a>(j: &'a mut Json, k: &str) -> &'a mut Json {
    obj(j).get_mut(k).unwrap()
}
fn arr(j: &mut Json) -> &mut Vec<Json> {
    let Json::Array(a) = j else { panic!() };
    a
}
fn v(n: i64) -> Json {
    Json::Number(n.to_string())
}
fn scale(j: &mut Json, s: i64) {
    match j {
        Json::Array(a) => a.iter_mut().for_each(|p| scale(p, s)),
        _ => *j = v(j.number::<i64>().unwrap() * s),
    }
}
fn moved(mut j: Json, s: i64) -> Json {
    for key in ["stock_bounds_xyz_mm", "footprint_x_mm"] {
        scale(field(&mut j, key), s);
    }
    let top = j.field("sketch_plane").unwrap().text().unwrap()[2..]
        .parse::<i64>()
        .unwrap()
        * s;
    *field(&mut j, "sketch_plane") = Json::String(format!("z={top}"));
    let a = field(&mut j, "profile_a");
    scale(field(a, "upper_wall_offset_mm"), s);
    for span in arr(field(a, "lower_wall_homogeneous_controls")) {
        for p in arr(span) {
            for c in &mut arr(p)[..2] {
                scale(c, s);
            }
        }
    }
    for key in ["x_interval_mm", "y_interval_mm"] {
        scale(field(field(&mut j, "profile_b"), key), s);
    }
    for tool in arr(field(&mut j, "tools")) {
        scale(field(tool, "depth_mm"), s);
    }
    obj(&mut j).insert(
        "frame".into(),
        parse(r#"{"origin":[27,-31,17],"axes":[[0,1,0],[0,0,1],[1,0,0]]}"#).unwrap(),
    );
    j
}

/// The map is a permutation followed by scaling and translation. Compare
/// every Cartesian coefficient by integer cross multiplication. This also
/// checks interface locations and not just the total volume.
fn orbit(j: &Json, volume: f64) {
    let a = certify_oblique_pockets(j).unwrap();
    let b = certify_oblique_pockets(&moved(j.clone(), 3)).unwrap();
    let observed: f64 = maps(&a.blocks).iter().map(chart_volume).sum();
    assert!((observed - volume).abs() < 2e-8, "{observed} != {volume}");
    assert_eq!(a.sources, b.sources);
    assert_eq!(a.incidence, b.incidence);
    assert_eq!(a.blocks.len(), b.blocks.len());
    for (p, q) in a.blocks.iter().zip(&b.blocks) {
        assert_eq!(p.id, q.id);
        assert_eq!(p.controls.len(), q.controls.len());
        for (u, v) in p.controls.iter().zip(&q.controls) {
            let [x, y, z, w] = u.map(i128::from);
            let [a, b, c, h] = v.map(i128::from);
            assert_eq!(
                [a * w, b * w, c * w],
                [
                    (27 * w + 3 * z) * h,
                    (-31 * w + 3 * x) * h,
                    (17 * w + 3 * y) * h
                ]
            );
        }
    }
    let mut names = vec![];
    for k in ["profile_a", "profile_b"] {
        let name = j
            .field(k)
            .unwrap()
            .field("id")
            .unwrap()
            .text()
            .unwrap()
            .to_string();
        for upper in [true, false] {
            assert!(a.sources.values().any(|s| *s
                == Source::Wall {
                    profile: name.clone(),
                    upper
                }));
        }
        assert!(a.sources.values().any(|s| *s
            == Source::Floor {
                profile: name.clone()
            }));
        names.push(name);
    }
    for upper in [false, true] {
        for profiles in [&names[..], &names[..1]] {
            assert!(a.sources.values().any(|s| *s
                == Source::End {
                    upper,
                    profiles: profiles.to_vec()
                }));
        }
    }
    for interface in a.incidence.interfaces {
        assert!(
            !a.sources.contains_key(&interface.first) && !a.sources.contains_key(&interface.second)
        );
    }
}

fn moments_add(m: &mut [f64; 4], d: f64, x: f64, y: f64, z: f64) {
    for (a, b) in m.iter_mut().zip([1., x, y, z]) {
        *a += b * d;
    }
}

struct R(u64);
impl R {
    fn n(&mut self, limit: i64) -> i64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((self.0 >> 32) % limit as u64) as i64
    }
}
fn sample(i: usize, r: &mut R) -> (Json, [f64; 4]) {
    let pieces = 2 + r.n(2);
    let (a, b) = (8 + r.n(2), 5 + r.n(2));
    let (da, db) = (22 + r.n(3), -11 + r.n(3));
    let (width, base) = (3 + r.n(3), 5 + r.n(3));
    let (mut t, mut x, mut y, mut dy) = (0, 2 + r.n(3), 1000 * (base - 1) - r.n(80), r.n(5) - 2);
    let mut intervals = vec![];
    let mut knots = vec![0, 0, 0];
    let mut spans = vec![];
    for n in 0..pieces {
        let dt = 1 + r.n(2);
        let next = dy + (if n % 2 == 0 { 1 } else { -1 }) * (1 + r.n(3));
        let mid = y + dt * dy;
        let end = mid + dt * next;
        spans.push([
            [1000 * x, y, 1000],
            [1000 * (x + dt), mid, 1000],
            [1000 * (x + 2 * dt), end, 1000],
        ]);
        intervals.push([t, t + dt]);
        t += dt;
        x += 2 * dt;
        y = end;
        dy = next;
        knots.push(t);
    }
    knots.extend([t, t]);
    let lo = spans[0][0][0] / 1000;
    let hi = x + 1 + r.n(4);
    let top = 10 + r.n(4);
    let cap = base + width + 4 + r.n(3);
    let j=parse(&format!(r#"{{"family":"oblique_blind_pockets_v1","stock_bounds_xyz_mm":[[-1,{hi}],[0,{cap}],[-2,{top}]],"sketch_plane":"z={top}","footprint_x_mm":[{lo},{x}],
      "profile_a":{{"id":"curve-{i}","degree":2,"knots":{knots:?},"parameter_spans":{intervals:?},"lower_wall_homogeneous_controls":{spans:?},"upper_wall_offset_mm":{width},"internal_join":"C1_not_C2","whole_loop_corner_order":"G0"}},
      "profile_b":{{"id":"strip-{i}","degree":1,"x_interval_mm":[{lo},{x}],"y_interval_mm":[{base},{}],"whole_loop_corner_order":"G0"}},
      "tools":[{{"profile":"curve-{i}","direction_per_depth":[0,[{da},100],-1],"depth_mm":{a}}},{{"profile":"strip-{i}","direction_per_depth":[0,[{db},100],-1],"depth_mm":{b}}}]}}"#,base+width)).unwrap();
    let mut m = [0.; 4];
    moments_add(
        &mut m,
        ((hi + 1) * cap * (top + 2)) as f64,
        (hi - 1) as f64 / 2.,
        cap as f64 / 2.,
        (top - 2) as f64 / 2.,
    );
    // Integrate continuous sections of the two cutter inequalities. Each
    // polynomial piece has degree <= 6 after the depth integration.
    let xg = gauss(5).unwrap();
    let tg = gauss(3).unwrap();
    for [p, q, h] in spans {
        let dx = (h[0] - p[0]) as f64 / 1000.;
        for &(u, wx) in &xg {
            let x = p[0] as f64 / 1000. + u * dx;
            let f = ((1. - u).powi(2) * p[1] as f64
                + 2. * u * (1. - u) * q[1] as f64
                + u * u * h[1] as f64)
                / 1000.;
            let z = (base as f64 - f) * 100. / (da - db) as f64;
            for (lo, hi) in [(0., z), (z, b as f64), (b as f64, a as f64)] {
                for &(s, wt) in &tg {
                    let t = lo + (hi - lo) * s;
                    let y = f + da as f64 * t / 100.;
                    let other = if t < (b as f64) {
                        base as f64 + db as f64 * t / 100.
                    } else {
                        y
                    };
                    let width = width as f64;
                    let d = wx * wt * dx * (hi - lo) * (width + (y - other).abs());
                    moments_add(&mut m, -d, x, (y + other + width) * 0.5, top as f64 - t);
                }
            }
        }
    }
    (j, [m[0], m[1] / m[0], m[2] / m[0], m[3] / m[0]])
}

#[test]
fn fifty_ordered_graphs_and_copies() {
    let mut r = R(893472);
    for i in 0..50 {
        let (j, expected) = sample(i, &mut r);
        orbit(&j, expected[0]);
    }
}
/// Evaluate all original and edited source sides in physical cutter
/// coordinates, independently of chart names or band numbering.
fn named_owners(j: &Json, depth: i64) {
    let body = certify_oblique_pockets(j).unwrap();
    let faces = body
        .blocks
        .iter()
        .zip(maps(&body.blocks))
        .map(|(p, m)| (&p.id, m))
        .collect::<BTreeMap<_, _>>();
    for (side, owner) in &body.sources {
        for r in [0.2, 0.5, 0.8] {
            let mut uvw = [r; 3];
            uvw[side.axis] = u8::from(side.upper) as f64;
            let p = faces[&side.block].evaluate(uvw).unwrap().position;
            let [x, y, z] = p;
            let t = 10. - z;
            let a = profile_lower(x) + 0.2 * t;
            let b = 3. - 0.1 * t;
            let delta = match owner {
                Source::Stock { axis, upper } => p[*axis] - if *upper { 10. } else { 0. },
                Source::Floor { profile } => {
                    t - if profile == "quadratic_c1" {
                        depth as f64
                    } else {
                        5.
                    }
                }
                Source::End { upper, profiles } => {
                    assert_eq!(profiles.len(), if t > 5. { 1 } else { 2 });
                    assert!((a..=a + 2.).contains(&y) || t < 5. && (b..=b + 2.).contains(&y));
                    x - if *upper { 9. } else { 1. }
                }
                Source::Wall { profile, upper } => {
                    let low = if profile == "quadratic_c1" {
                        a
                    } else {
                        assert!(t < 5.);
                        b
                    };
                    let (l, h) = if t < 5. { (a.min(b), a.max(b)) } else { (a, a) };
                    assert!((low - if *upper { h } else { l }).abs() < 1e-10);
                    y - low - if *upper { 2. } else { 0. }
                }
            };
            assert!(delta.abs() < 1e-10, "{side:?} {owner:?} {p:?}");
        }
    }
}
#[test]
fn named_orbits_and_replay() {
    let mut j = historical();
    for (depth, loss) in [(7, 0.), (8, 16.)] {
        *field(&mut arr(field(&mut j, "tools"))[0], "depth_mm") = v(depth);
        orbit(&j, independent_material_volume() - loss);
        named_owners(&j, depth);
    }
    let mut model = interchange::build(&j).unwrap();
    *field(&mut model, "recipe") = historical();
    assert!(interchange::audit(&model).is_err());
    let mut j = sample(9, &mut R(7282)).0;
    let a = certify_oblique_pockets(&j).unwrap();
    *field(field(&mut j, "profile_a"), "id") = Json::String("new".into());
    assert!(certify_oblique_pockets(&j).is_err());
    *field(&mut arr(field(&mut j, "tools"))[0], "profile") = Json::String("new".into());
    let b = certify_oblique_pockets(&j).unwrap();
    assert_ne!(a.sources, b.sources);
    assert_eq!(a.blocks, b.blocks);
}

#[test]
fn near_misses_and_atomic_cli() {
    let raw = historical().to_string();
    let failures = [
        ("\"depth_mm\":5", "\"depth_mm\":7"),
        ("\"depth_mm\":5", "\"depth_mm\":3"),
        ("\"depth_mm\":7", "\"depth_mm\":10"),
        ("[1,5]", "[1,2]"),
        ("[1,5]", "[-1,10]"),
        ("[1,5]", "[2,0]"),
        ("[1,5]", "[1,20]"),
        ("[3,5]", "[4,6]"),
        ("[3,5]", "[2,4]"),
        ("[3,5]", "[3,6]"),
        ("[1,9]", "[0,9]"),
        ("[0,10]", "[0,8]"),
        ("z=10", "z=11"),
        ("0,0,0,1,2", "0,0,0,2,2"),
        ("[0,1],[1,2]", "[0,1],[2,3]"),
        ("7000,2000,1000", "7000,2001,1000"),
        ("7000,2000,1000", "7001,2000,1000"),
        ("7000,2000,1000", "7000,2000,1001"),
        ("9000,2032,1000", "9000,2016,1000"),
        ("C1_not_C2", "C2"),
        ("quadratic_c1", "linear_rectangle"),
        ("\"degree\":2", "\"degree\":3"),
        ("\"degree\":2", "\"degree\":2,\"ref\":0"),
        (
            "\"profile\":\"quadratic_c1\"",
            "\"profile\":\"linear_rectangle\"",
        ),
    ];
    for (old, new) in failures {
        let bad = raw.replacen(old, new, 1);
        assert_ne!(raw, bad);
        let bad = parse(&bad).unwrap();
        assert!(interchange::build(&bad).is_err(), "{old} -> {new}");
        assert!(interchange::build(&moved(bad, 3)).is_err(), "moved: {new}");
    }
    let mut bad = moved(historical(), 2);
    *field(field(&mut bad, "frame"), "axes") = parse("[[0,1,0],[0,0,1],[-1,0,0]]").unwrap();
    assert!(interchange::build(&bad).is_err());
    let tmp = std::env::temp_dir().join(format!("pocket_refusal_{}", std::process::id()));
    std::fs::create_dir(&tmp).unwrap();
    let (input, out) = (tmp.join("in.json"), tmp.join("out.json"));
    std::fs::write(&out, "accepted").unwrap();
    std::fs::write(&input, bad.to_string()).unwrap();
    assert!(!Command::new(env!("CARGO_BIN_EXE_solidcraft-trivariate"))
        .arg("build")
        .arg(input)
        .arg(&out)
        .output()
        .unwrap()
        .status
        .success());
    assert_eq!(std::fs::read_to_string(out).unwrap(), "accepted");
    std::fs::remove_dir_all(tmp).unwrap();
}

#[test]
fn generated_reopen_and_step() {
    let mut r = R(893472);
    for i in 0..3 {
        let (j, [v, x, y, z]) = sample(i, &mut r);
        for (k, (design, expected)) in [
            (j.clone(), [v, x, y, z]),
            (
                moved(j, 3),
                [27. * v, 27. + 3. * z, -31. + 3. * x, 17. + 3. * y],
            ),
        ]
        .into_iter()
        .enumerate()
        {
            let model = interchange::build(&design).unwrap();
            let reopened = parse(&model.to_string()).unwrap();
            interchange::audit(&reopened).unwrap();
            let step = export_step(&reopened).unwrap();
            assert!(step.contains("MANIFOLD_SOLID_BREP"));
            if let Ok(occt) = std::env::var("STATION_OCCT") {
                let file = std::path::Path::new(&std::env::var("STATION_OUT").unwrap())
                    .join(format!("ordered-{i}-{k}.step"));
                std::fs::write(&file, step).unwrap();
                let out = Command::new(occt).arg(file).output().unwrap();
                assert!(
                    out.status.success(),
                    "{}",
                    String::from_utf8_lossy(&out.stderr)
                );
                let result = String::from_utf8_lossy(&out.stdout);
                let read = result
                    .lines()
                    .last()
                    .unwrap()
                    .split_whitespace()
                    .map(|s| s.parse::<f64>().unwrap())
                    .collect::<Vec<_>>();
                assert_eq!(read.len(), 4);
                for (a, b) in read.into_iter().zip(expected) {
                    assert!((a - b).abs() < 2e-8 * b.abs().max(1.), "{a} != {b}");
                }
            }
        }
    }
}
