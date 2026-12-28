//! Opt-in P3: analytic material does not depend on the layout or the circle's chords.
#[path = "references/stations/mod.rs"]
mod data;
use data::{array, circle, disk, fields, oracle, rect, sketch};
use solidcraft_trivariate::{
    json::{parse, Json},
    nurbs_body::NurbsBody,
    section_patches::{
        quality::Level,
        search::{plan_section, plan_with_bridges, EditError, Selected},
        NativeFeature,
    },
};
use std::{collections::BTreeSet, f64::consts::PI};

#[derive(Clone, Copy)]
enum Rim {
    Box(i64, i64),
    Oval(i64, i64),
}
use Rim::*;
impl Rim {
    fn area(self) -> f64 {
        match self {
            Box(a, b) => (4 * a * b) as f64,
            Oval(a, b) => PI * (a * b) as f64,
        }
    }
    fn inside(self, x: f64, y: f64) -> bool {
        match self {
            Box(a, b) => x.abs() < a as f64 && y.abs() < b as f64,
            Oval(a, b) => (x / a as f64).hypot(y / b as f64) < 1.0,
        }
    }
}
struct Drawing {
    stock: Rim,
    cuts: Vec<([i64; 2], Rim)>,
    h: i64,
}
type CopyMap = [i64; 5];
const ID: CopyMap = [1, 0, 1, 0, 0];
const TURN: CopyMap = [3, 4, 5, 131, -89];

fn integer(n: i64) -> Json {
    Json::Number(n.to_string())
}
fn rim(r: Rim, id: &str, [x, y]: [i64; 2], h: Option<i64>, [a, b, _, tx, ty]: CopyMap) -> String {
    let (source, key) = match r {
        Box(w, d) => (rect(id, x, y, w, d, h), "vertices"),
        Oval(..) => (
            h.map_or_else(|| disk(1), |z| circle(id, [0, 0], 1, z)),
            "controls",
        ),
    };
    let mut j = parse(&source).unwrap();
    let obj = if key == "vertices" {
        &mut j
    } else {
        &mut array(fields(&mut j).get_mut("nurbs_entities").unwrap())[0]
    };
    for p in array(fields(obj).get_mut(key).unwrap()) {
        let p = array(p);
        let (u, v) = (p[0].number::<i64>().unwrap(), p[1].number::<i64>().unwrap());
        let (u, v, w) = if let Oval(rx, ry) = r {
            let w = p[2].number::<i64>().unwrap();
            (u * rx + x * w, v * ry + y * w, w)
        } else {
            (u, v, 1)
        };
        p[0] = integer(a * u - b * v + tx * w);
        p[1] = integer(b * u + a * v + ty * w);
    }
    j.to_string()
}
impl Drawing {
    fn input(&self, t: CopyMap, delta: i64) -> Json {
        let height = (self.h + delta) * t[2];
        let holes = self
            .cuts
            .iter()
            .enumerate()
            .map(|(i, &(p, r))| rim(r, &format!("h{i}"), p, Some(height), t))
            .collect::<Vec<_>>();
        sketch(&rim(self.stock, "s", [0, 0], None, t), &holes, height)
    }
    fn check(&self, t: CopyMap, s: &Selected, step: bool) {
        let [a, b, k, tx, ty] = t.map(|x| x as f64);
        let mut area = self.stock.area();
        let (mut mx, mut my) = (0., 0.);
        for &([x, y], r) in &self.cuts {
            area -= r.area();
            mx -= x as f64 * r.area();
            my -= y as f64 * r.area();
        }
        let h = self.h as f64 * k;
        let expected = [
            area * k * k * h,
            tx + (a * mx - b * my) / area,
            ty + (b * mx + a * my) / area,
            h / 2.,
        ];
        let body = &s.refined.body;
        let measured = oracle::checked_moments(body, true, |[x, y, z]| {
            let (x, y) = (x - tx, y - ty);
            let (u, v) = ((a * x + b * y) / (k * k), (a * y - b * x) / (k * k));
            z > 0.
                && z < h
                && self.stock.inside(u, v)
                && self
                    .cuts
                    .iter()
                    .all(|&([cx, cy], r)| !r.inside(u - cx as f64, v - cy as f64))
        })
        .unwrap();
        assert!(
            oracle::compare(measured, expected),
            "native {measured:?} vs {expected:?}"
        );
        assert!(s.refined.report.volume_ceiling <= 50);
        assert_eq!(&NurbsBody::from_json(&body.to_json()).unwrap(), body);
        if step {
            let data = body.export_step().unwrap();
            if std::env::var_os("STATION_OCCT").is_some() {
                let m = oracle::readback(&data).unwrap();
                assert!(oracle::compare(m, expected), "STEP {m:?} vs {expected:?}");
            }
        }
        let mut ids = BTreeSet::new();
        let add = |id: &str, r: Rim| match r {
            Oval(..) => vec![format!("{id}-c")],
            Box(..) => (0..4).map(|i| format!("{id}-e{i}")).collect(),
        };
        let mut expected = BTreeSet::from_iter(add("s", self.stock));
        for (i, &(_, r)) in self.cuts.iter().enumerate() {
            expected.extend(add(&format!("h{i}"), r));
        }
        for w in &body.boundary_regions {
            if w.region.axis == 2 {
                continue;
            }
            let entity = w.lineage.field("sketch_entity_id").unwrap().text().unwrap();
            let id = entity.split_once('-').unwrap().0;
            assert_eq!(
                w.lineage.field("operation_id").unwrap().text().unwrap(),
                format!("{id}-op")
            );
            if id != "s" {
                assert_eq!(w.lineage.field("role").unwrap().text(), Ok("through_wall"));
            }
            ids.insert(entity.to_owned());
        }
        assert_eq!(ids, expected);
    }
}
fn check(d: Drawing, step: bool) {
    let (a, b) = (d.input(ID, 0), d.input(TURN, 0));
    let first = plan_with_bridges(&a).unwrap_or_else(|e| panic!("input {a}: {e:?}"));
    let copy = plan_with_bridges(&b).unwrap();
    assert_ne!(first.refined.report.level, Level::C);
    assert_eq!(
        (first.winner, first.strict, first.stop),
        (copy.winner, copy.strict, copy.stop)
    );
    assert_eq!(first.refined.report, copy.refined.report);
    for (job, s, t) in [(&a, &first, ID), (&b, &copy, TURN)] {
        d.check(t, s, step);
        assert!(plan_section(job).is_err());
        let f = NativeFeature::compile_locked_section("locked".into(), job.clone())
            .expect("store curve layout");
        let text = f.revision().0;
        drop(f);
        let mut f = NativeFeature::from_json(&parse(&text).unwrap())
            .expect("reopen curves without a live plan");
        assert_eq!(f.body(), &s.refined.body);
        assert_eq!(f.revision().0, text);
        if step {
            f.edit_locked_section(d.input(t, 1)).unwrap();
            let mut reopened = NativeFeature::from_json(&parse(&f.revision().0).unwrap()).unwrap();
            reopened.edit_locked_section(job.clone()).unwrap();
            assert_eq!(reopened.revision().0, text);
        }
        if step {
            let raised = d.input(t, 1);
            let next = s.realization.edit(job, &s.refined.body, &raised).unwrap();
            assert_eq!(next.report.grids, s.refined.report.grids);
            let back = s.realization.edit(&raised, &next.body, job).unwrap();
            assert_eq!(back, s.refined);
        }
    }
    assert_eq!(
        first.realization.edit(&a, &first.refined.body, &b).unwrap(),
        copy.refined
    );
}
#[test]
fn translated_oblique_copies_preserve_plan_material_step_and_locks() {
    for (stock, cuts) in [
        (Box(24, 20), vec![([1, 2], Oval(4, 4))]),
        (Box(24, 20), vec![([0, 0], Oval(5, 5))]),
        (
            Box(24, 20),
            vec![([-8, 2], Oval(4, 4)), ([9, -3], Oval(3, 3))],
        ),
        (
            Box(24, 20),
            vec![([-9, 1], Oval(4, 4)), ([9, -1], Box(4, 5))],
        ),
        (Oval(11, 11), vec![]),
        (Oval(18, 18), vec![([1, 1], Oval(6, 6))]),
        (Oval(17, 11), vec![]),
        (Box(24, 20), vec![([-1, 1], Oval(6, 4))]),
    ] {
        check(Drawing { stock, cuts, h: 6 }, true);
    }
}

#[test]
fn refuses_nested_and_touching_curves_and_locked_shape_change() {
    let mut d = Drawing {
        stock: Box(24, 20),
        cuts: vec![([1, 2], Oval(4, 4))],
        h: 6,
    };
    for t in [ID, TURN] {
        let old = d.input(t, 0);
        let plan = plan_with_bridges(&old).unwrap();
        let previous = plan.refined.body.to_json();
        d.cuts[0].0 = [2, 2];
        assert_eq!(
            plan.realization
                .edit(&old, &plan.refined.body, &d.input(t, 0))
                .unwrap_err(),
            EditError::ChangedSection
        );
        d.cuts[0].0 = [1, 2];
        for entry in [
            ([1, 2], Oval(2, 1)),
            ([20, 1], Oval(4, 3)),
            ([4, 3], Oval(3, 4)),
        ] {
            d.cuts.push(entry);
            let bad = d.input(t, 0);
            let saved = bad.clone();
            assert!(plan_with_bridges(&bad).is_err());
            assert_eq!(bad, saved);
            d.cuts.pop();
        }
        assert_eq!(plan.refined.body.to_json(), previous);
    }
}

#[test]
fn fifty_independent_rational_drawings_and_copies() {
    let mut state = 0x519d42_u64;
    let mut draw = |limit: i64| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as i64 % limit
    };
    let mut unique = BTreeSet::new();
    for i in 0..50 {
        let (x, y) = (draw(5) - 2, draw(5) - 2);
        let (w, h) = (22 + draw(5), 18 + draw(4));
        let (a, b) = (4 + draw(3), 4 + draw(2));
        let (stock, cuts) = match i % 5 {
            0 => (Oval(w, h), vec![]),
            1 => (Box(w, h), vec![([x, y], Oval(a, a))]),
            2 => (Box(w, h), vec![([x, y], Oval(a, b))]),
            3 => (
                Box(w, h),
                vec![([-9, y], Oval(3 + draw(2), 4)), ([9, x], Oval(3, 3))],
            ),
            _ => (Box(w, h), vec![([-9, y], Oval(4, 4)), ([9, x], Box(3, 4))]),
        };
        let d = Drawing {
            stock,
            cuts,
            h: 6 + draw(5),
        };
        assert!(unique.insert(d.input(ID, 0).to_string()));
        check(d, false);
    }
}

#[test]
fn curved_lock_survives_process_restart_and_refuses_partial_arc() {
    use std::{
        io::{Read, Write},
        process::{Command, Stdio},
    };
    const RESTART: &str = "SCT_CURVED_LOCK_READER";
    let drawing = Drawing {
        stock: Oval(18, 18),
        cuts: vec![([1, 2], Oval(6, 6))],
        h: 6,
    };
    if std::env::var_os(RESTART).is_some() {
        let mut bytes = String::new();
        std::io::stdin().read_to_string(&mut bytes).unwrap();
        let mut saved = parse(&bytes).unwrap();
        let mut f = NativeFeature::from_json(&saved).unwrap();
        assert_eq!(f.revision().0, bytes);
        f.edit_locked_section(drawing.input(TURN, 1)).unwrap();
        f.edit_locked_section(drawing.input(TURN, 0)).unwrap();
        assert_eq!(f.revision().0, bytes);
        // Each of the four original outer spans has two restrictions.
        let wall = saved
            .field("section")
            .unwrap()
            .field("replay")
            .unwrap()
            .field("walls")
            .unwrap()
            .items()
            .unwrap()[0]
            .field("pieces")
            .unwrap()
            .items()
            .unwrap();
        assert_eq!(wall.len(), 8);
        for pair in wall.chunks_exact(2) {
            assert_eq!(pair[0].items().unwrap()[2], pair[1].items().unwrap()[1]);
        }
        let mut part = &mut saved;
        for key in ["section", "replay", "walls", "0", "pieces", "0", "2"] {
            part = match part {
                Json::Object(map) => map.get_mut(key).unwrap(),
                Json::Array(list) => &mut list[key.parse::<usize>().unwrap()],
                _ => panic!("invalid wall path"),
            };
        }
        *part = parse("[1,3]").unwrap();
        assert!(NativeFeature::from_json(&saved).is_err());
        return;
    }
    let bytes = NativeFeature::compile_locked_section("restart".into(), drawing.input(TURN, 0))
        .unwrap()
        .revision()
        .0;
    let mut child = Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "curved_lock_survives_process_restart_and_refuses_partial_arc",
        ])
        .env(RESTART, "1")
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(bytes.as_bytes())
        .unwrap();
    assert!(child.wait().unwrap().success());
}
