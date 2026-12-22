//! Independent boundary integral on convex end polygons and a circular rail.
//! No interior quadrangulation, NURBS control points or production predicates.
#[path = "references/stations/mod.rs"]
mod data;
use data::{oracle::*, *};
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::{parse, Json},
    section_patches::NativeFeature,
    stations::{loft, Frame, Level},
};
#[path = "counterexamples/polygon_round.rs"]
mod invalid;
#[path = "references/polygon_round.rs"]
mod reference;
#[path = "regressions/polygon_round.rs"]
mod regressions;

type P = [i64; 2];
fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}
fn level(s: &str, h: i64) -> Level {
    Level {
        height: q(h),
        section: sketch(s, &[], 8),
        shift: 0,
    }
}
fn pair(v: &[P], r: i64, h: i64) -> [Level; 2] {
    [level(&poly("p", v, None), 0), level(&disk(r), h)]
}
fn check(v: &[P], r: i64, h: i64) {
    let s =
        loft(&Frame::default(), &pair(v, r, h)).unwrap_or_else(|e| panic!("{v:?} -> r={r}: {e}"));
    let inside = reference::classifier(v, r as f64, h as f64);
    let m = checked_moments(&s.body, false, inside).unwrap();
    let expected = reference::analytic(v, r as f64, h as f64);
    assert!(close(m[0], expected), "{v:?}: {m:?} vs {expected}");
    assert_eq!(s.matrix_error_mm, q(0));
    assert_eq!(s.analysis(), "deferred");
    for i in 0..v.len() {
        let id = format!("wall/0/p-e{i}/s-c");
        assert!(
            s.body.boundary_regions.iter().any(|r| r.feature == id),
            "missing {id}"
        );
    }
    let mut f = Frame::default();
    f.axes.rotate_left(1);
    f.origin = [-1, 7, 9].map(q);
    let scaled = v.iter().map(|p| p.map(|x| 2 * x)).collect::<Vec<_>>();
    let copy = loft(&f, &pair(&scaled, 2 * r, 2 * h)).unwrap();
    assert_eq!(s.body.interfaces, copy.body.interfaces);
    assert_eq!(s.within_limit(), copy.within_limit());
    assert!(compare(
        integrate(&copy.body, None).unwrap(),
        [8. * m[0], 2. * m[3] - 1., 2. * m[1] + 7., 2. * m[2] + 9.]
    ));
}
fn hexagon() -> Vec<P> {
    vec![[10, 0], [5, 9], [-5, 9], [-10, 0], [-5, -9], [5, -9]]
}
fn contours() -> Vec<Vec<P>> {
    vec![
        hexagon(),
        vec![[10, 0], [3, 10], [-8, 6], [-8, -6], [3, -10]],
        vec![
            [10, 4],
            [4, 10],
            [-4, 10],
            [-10, 4],
            [-10, -4],
            [-4, -10],
            [4, -10],
            [10, -4],
        ],
        vec![[0, 0], [12, 0], [18, 10], [12, 20], [0, 20], [-6, 10]],
    ]
}
#[test]
fn convex_contours() {
    for v in contours() {
        check(&v, 9, 13);
    }
}
#[test]
fn generated() {
    let mut seed = 0x5c6015_u64;
    let mut pick = |max: i64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i64 % max
    };
    let mut seen = std::collections::BTreeSet::new();
    for i in 0..50 {
        let (a, b) = (6 + pick(6), 6 + pick(6));
        let (u, w) = (2 + pick(3), 2 + pick(3));
        let mut v = match i % 3 {
            0 => vec![[a, 0], [u, b], [-a, w], [-a, -w], [u, -b]],
            1 => vec![[a, 0], [u, b], [-u, b], [-a, 0], [-u, -b], [u, -b]],
            _ => vec![
                [a, w],
                [u, b],
                [-u, b],
                [-a, w],
                [-a, -w],
                [-u, -b],
                [u, -b],
                [a, -w],
            ],
        };
        let (dx, dy) = (pick(5) - 2, pick(5) - 2);
        for p in &mut v {
            p[0] += dx;
            p[1] += dy;
        }
        let (r, h) = (6 + pick(6), 9 + pick(7));
        assert!(seen.insert((v.clone(), r, h)));
        check(&v, r, h);
    }
}
fn design(v: &[P], r: i64) -> Json {
    let [a, b] = pair(v, r, 11);
    parse(&format!(r#"{{"schema":"station_solid_v1","frame":null,"law":{{"kind":"loft","levels":[{{"height":0,"shift":0,"section":{}}},{{"height":11,"shift":0,"section":{}}}]}}}}"#,a.section,b.section)).unwrap()
}
#[test]
fn reverse_and_three_levels() {
    let v = hexagon();
    let [a, b] = pair(&v, 9, 11);
    let forward = loft(&Frame::default(), &[a.clone(), b.clone()]).unwrap();
    let reverse = loft(
        &Frame::default(),
        &[
            Level {
                height: q(0),
                ..b.clone()
            },
            Level {
                height: q(11),
                ..a.clone()
            },
        ],
    )
    .unwrap();
    let triple = loft(
        &Frame::default(),
        &[a.clone(), b.clone(), Level { height: q(22), ..a }],
    )
    .unwrap();
    let m = integrate(&forward.body, None).unwrap();
    assert!(compare(
        integrate(&reverse.body, None).unwrap(),
        [m[0], m[1], m[2], 11. - m[3]]
    ));
    assert!(compare(
        integrate(&triple.body, None).unwrap(),
        [2. * m[0], m[1], m[2], 11.]
    ));
    assert!(triple.body.parents.iter().all(|p| p.shape[2] == 3));
    assert!(forward.within_limit());
}
#[test]
fn replay_and_refusals() {
    for v in contours() {
        let mut f = NativeFeature::compile_station("part".into(), design(&v, 8)).unwrap();
        let text = f.revision().0;
        let reopened = NativeFeature::from_json(&parse(&text).unwrap()).unwrap();
        assert_eq!(reopened.revision().0, text);
        let step = reopened.export_feature_step().unwrap();
        if std::env::var_os("STATION_OCCT").is_some() {
            assert!(compare(
                readback(&step).unwrap(),
                integrate(f.body(), None).unwrap()
            ));
        }
        let old_links = f.body().interfaces.clone();
        f.edit_station(design(&v, 9)).unwrap();
        assert_eq!(f.body().interfaces, old_links);
        let saved = f.revision();
        let u = invalid::NO_KERNEL;
        assert!(loft(&Frame::default(), &pair(&u, 9, 11)).is_err());
        assert!(f.edit_station(design(&u, 9)).is_err());
        assert_eq!(f.revision(), saved);
        let [a, mut b] = pair(&v, 8, 11);
        b.shift = 1;
        assert!(loft(&Frame::default(), &[a.clone(), b.clone()]).is_err());
        b.shift = 0;
        b.section = sketch(&disk(8), &[circle("h", [0, 0], 3, 8)], 8);
        assert!(loft(&Frame::default(), &[a, b]).is_err());
    }
}
