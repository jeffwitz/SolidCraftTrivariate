//! Independent section oracle: ray parity, disk membership, shoelace and
//! Simpson's rule (quadratic area in physical height). No chart matching.
#[path = "references/stations/mod.rs"]
mod data;
use data::{oracle::*, *};
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::{parse, Json},
    section_patches::NativeFeature,
    stations::{loft, Frame, Level},
};
use std::f64::consts::PI;

type P = [i64; 2];
fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}
#[derive(Clone, Debug)]
enum Hole {
    Disc(P, i64),
    Poly(Vec<P>),
}
#[derive(Clone, Debug)]
struct Slice {
    outer: Vec<P>,
    holes: Vec<Hole>,
}
impl Slice {
    fn section(&self, s: i64) -> Json {
        let scaled = |p: &[P]| p.iter().map(|p| p.map(|x| x * s)).collect::<Vec<_>>();
        let cuts = self
            .holes
            .iter()
            .enumerate()
            .map(|(i, h)| {
                let id = format!("b{i}");
                match h {
                    Hole::Disc(c, r) => circle(&id, c.map(|v| v * s), r * s, 8),
                    Hole::Poly(p) => poly(&id, &scaled(p), Some(8)),
                }
            })
            .collect::<Vec<_>>();
        sketch(&poly("stock", &scaled(&self.outer), None), &cuts, 8)
    }
    fn level(&self, h: i64, s: i64) -> Level {
        Level {
            height: q(h * s),
            section: self.section(s),
            shift: 0,
        }
    }
}
fn polygon(a: &[P], b: &[P], t: f64, [x, y]: [f64; 2]) -> (f64, bool) {
    let vertex = |i: usize| -> [f64; 2] {
        std::array::from_fn(|k| (1. - t) * a[i][k] as f64 + t * b[i][k] as f64)
    };
    let mut area = 0.;
    let mut inside = false;
    for i in 0..a.len() {
        let [u, v] = vertex(i);
        let [p, r] = vertex((i + 1) % a.len());
        area += u * r - v * p;
        if (v > y) != (r > y) && x < u + (p - u) * (y - v) / (r - v) {
            inside = !inside;
        }
    }
    (area.abs() / 2., inside)
}
fn oracle(a: &Slice, b: &Slice, t: f64, p: [f64; 2]) -> (f64, bool) {
    let (mut area, mut inside) = polygon(&a.outer, &b.outer, t, p);
    for (a, b) in a.holes.iter().zip(&b.holes) {
        let (da, cut) = match (a, b) {
            (Hole::Poly(a), Hole::Poly(b)) => polygon(a, b, t, p),
            (Hole::Disc(u, r), Hole::Disc(v, s)) => {
                let mix = |a: i64, b: i64| a as f64 * (1. - t) + b as f64 * t;
                let radius = mix(*r, *s);
                (
                    PI * radius * radius,
                    (p[0] - mix(u[0], v[0])).hypot(p[1] - mix(u[1], v[1])) < radius,
                )
            }
            _ => unreachable!(),
        };
        area -= da;
        inside &= !cut;
    }
    (area, inside)
}
fn verify(a: &Slice, b: &Slice, h: i64, limit: bool) {
    let base = loft(&Frame::default(), &[a.level(0, 1), b.level(h, 1)])
        .unwrap_or_else(|e| panic!("{e}: {a:?} -> {b:?}"));
    assert_eq!(base.matrix_error_mm, q(0));
    assert_eq!(base.analysis(), "deferred");
    if limit {
        assert!(base.within_limit(), "{a:?}->{b:?}")
    }
    let m = checked_moments(&base.body, false, |[x, y, z]| {
        oracle(a, b, z / h as f64, [x, y]).1
    })
    .unwrap();
    let area = |t| oracle(a, b, t, [0., 0.]).0;
    let volume = (area(0.) + 4. * area(0.5) + area(1.)) * h as f64 / 6.;
    assert!(close(m[0], volume), "{m:?} vs {volume}");
    let mut expected = std::collections::BTreeSet::from(["start".to_owned(), "end".to_owned()]);
    for k in 0..a.outer.len() {
        expected.insert(format!("wall/0/stock-e{k}/stock-e{k}"));
    }
    for (i, hole) in a.holes.iter().enumerate() {
        match hole {
            Hole::Disc(..) => {
                expected.insert(format!("wall/0/b{i}-c/b{i}-c"));
            }
            Hole::Poly(p) => {
                for k in 0..p.len() {
                    expected.insert(format!("wall/0/b{i}-e{k}/b{i}-e{k}"));
                }
            }
        }
    }
    let labels: std::collections::BTreeSet<_> = base
        .body
        .boundary_regions
        .iter()
        .map(|r| r.feature.clone())
        .collect();
    assert_eq!(expected, labels);
    let mut f = Frame::default();
    f.axes.rotate_left(1);
    f.origin = [-5, 17, 8].map(q);
    let copy = loft(&f, &[a.level(0, 3), b.level(h, 3)]).unwrap();
    assert_eq!(copy.within_limit(), base.within_limit());
    assert_eq!(copy.body.interfaces, base.body.interfaces);
    assert!(compare(
        integrate(&copy.body, None).unwrap(),
        [27. * m[0], 3. * m[3] - 5., 3. * m[1] + 17., 3. * m[2] + 8.]
    ));
}
fn pair(hex: bool) -> (Slice, Slice) {
    let (a, b) = if hex {
        (
            vec![
                [-10, -16],
                [10, -16],
                [20, 0],
                [10, 16],
                [-10, 16],
                [-20, 0],
            ],
            vec![[-9, -15], [12, -17], [21, 1], [9, 17], [-12, 14], [-18, -2]],
        )
    } else {
        (
            vec![[-18, -16], [18, -16], [18, 16], [-18, 16]],
            vec![[-19, -18], [20, -18], [15, 17], [-15, 17]],
        )
    };
    (
        Slice {
            outer: a,
            holes: vec![Hole::Disc([0, 0], 4)],
        },
        Slice {
            outer: b,
            holes: vec![Hole::Disc([1, -1], 6)],
        },
    )
}
fn two() -> (Slice, Slice) {
    let (mut a, mut b) = pair(false);
    a.holes = vec![
        Hole::Disc([-8, 0], 3),
        Hole::Poly(vec![[5, -4], [11, -4], [11, 4], [5, 4]]),
    ];
    b.holes = vec![
        Hole::Disc([-6, 1], 4),
        Hole::Poly(vec![[6, -5], [13, -4], [11, 6], [4, 5]]),
    ];
    (a, b)
}
fn design(a: &Slice, b: &Slice, h: i64) -> Json {
    parse(&format!(r#"{{"schema":"station_solid_v1","frame":null,"law":{{"kind":"loft","levels":[{{"height":0,"shift":0,"section":{}}},{{"height":{h},"shift":0,"section":{}}}]}}}}"#,a.section(1),b.section(1))).unwrap()
}
#[test]
fn moving_polygon_and_circle() {
    for hex in [false, true] {
        let (a, b) = pair(hex);
        verify(&a, &b, 23, true);
    }
}
#[test]
fn independent_polygon_and_disk() {
    let (a, b) = two();
    verify(&a, &b, 18, false);
    let s = loft(
        &Frame::default(),
        &[a.level(0, 1), b.level(18, 1), a.level(36, 1)],
    )
    .unwrap();
    let t = loft(&Frame::default(), &[a.level(0, 1), b.level(18, 1)]).unwrap();
    assert!(s.body.parents.iter().all(|p| p.shape[2] == 3));
    assert!(close(
        integrate(&s.body, None).unwrap()[0],
        2. * integrate(&t.body, None).unwrap()[0]
    ));
}
#[test]
fn fifty_distinct_motions() {
    let mut seed = 0x9be345u64;
    let mut draw = |m| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % m) as i64
    };
    for i in 0..50 {
        let (mut a, mut b) = pair(i % 2 == 0);
        let w = draw(4);
        b.outer[0][0] -= w;
        a.holes[0] = Hole::Disc([draw(3) - 1, draw(3) - 1], 4 + draw(2));
        b.holes[0] = Hole::Disc([draw(3) - 1, draw(3) - 1], 5 + draw(2));
        verify(&a, &b, 15 + i, true);
    }
}
#[test]
fn polygon_opening() {
    let (mut a, mut b) = pair(false);
    a.holes = vec![Hole::Poly(vec![[-5, -4], [5, -4], [5, 4], [-5, 4]])];
    b.holes = vec![Hole::Poly(vec![[-5, -5], [7, -3], [6, 6], [-7, 6]])];
    verify(&a, &b, 15, true);
}
#[test]
fn persist_step_edit_and_refuse() {
    for (a, b) in [pair(false), pair(true), two()] {
        let mut f = NativeFeature::compile_station("duct".into(), design(&a, &b, 20)).unwrap();
        let reopened = NativeFeature::from_json(&f.to_json()).unwrap();
        assert_eq!(f.revision(), reopened.revision());
        let step = reopened.export_feature_step().unwrap();
        if std::env::var_os("STATION_OCCT").is_some() {
            assert!(compare(
                integrate(reopened.body(), None).unwrap(),
                readback(&step).unwrap()
            ));
        }
        f.edit_station(design(&a, &b, 21)).unwrap();
        let before = f.to_json();
        let mut changed = b.clone();
        changed.holes.pop();
        assert!(f.edit_station(design(&a, &changed, 21)).is_err());
        assert_eq!(f.to_json(), before);
        let mut collapse = a.clone();
        collapse.outer = a.outer.iter().map(|p| p.map(|x| -2 * x)).collect();
        assert!(f.edit_station(design(&a, &collapse, 21)).is_err());
        assert_eq!(f.to_json(), before);
    }
}
#[test]
fn transient_collision_and_blind_cut() {
    let (mut a, mut b) = pair(false);
    a.holes = vec![Hole::Disc([-9, 0], 3), Hole::Disc([8, 0], 3)];
    b.holes = vec![Hole::Disc([8, 0], 3), Hole::Disc([-9, 0], 3)];
    for s in [1, 3] {
        let mut f = Frame::default();
        if s > 1 {
            f.axes.rotate_left(1);
            f.origin = [13, 12, -7].map(q);
        }
        assert!(loft(&f, &[a.level(0, s), b.level(20, s)]).is_err());
        let mut blind = b.level(13, s);
        blind.section = sketch(
            &poly("stock", &b.outer, None),
            &[circle("b0", [1, 2], 3, 6)],
            8,
        );
        assert!(loft(&f, &[pair(false).0.level(0, s), blind]).is_err());
    }
}
#[test]
fn fifty_independent_mixed_motions() {
    // Distinct slopes of the outside and independent translation, size
    // and taper of the apertures. The stock is not a stationary slot tree.
    let mut seed = 0x4d7864748u64;
    let mut delta = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % 3) as i64 - 1
    };
    for i in 0..50 {
        let (mut a, mut b) = two();
        a.holes[0] = Hole::Disc([-8, delta()], 3);
        b.holes[0] = Hole::Disc([-7 + delta(), delta()], 3 + (i % 2));
        b.holes[1] = Hole::Poly(vec![
            [6 + delta(), -5],
            [13, -4 + delta()],
            [11 + delta(), 6],
            [4, 5 + delta()],
        ]);
        b.outer[0][0] += delta();
        b.outer[2][1] += delta();
        verify(&a, &b, 16 + i, false);
    }
}

#[test]
fn translating_stock_and_three_independent_cuts() {
    // All profiles are understood by the rectangular classifier. Unlike
    // stationary slots, every separating chord must move with the stock.
    let (mut a, mut b) = pair(false);
    a.outer = vec![[-30, -10], [30, -10], [30, 10], [-30, 10]];
    b.outer = vec![[-31, -12], [35, -12], [35, 12], [-31, 12]];
    a.holes = vec![
        Hole::Disc([-20, 1], 3),
        Hole::Disc([1, 0], 4),
        Hole::Disc([20, 0], 5),
    ];
    b.holes = vec![
        Hole::Disc([-19, 0], 4),
        Hole::Disc([2, -1], 5),
        Hole::Disc([23, 1], 4),
    ];
    verify(&a, &b, 22, true);
}

#[test]
fn multiple_sources_may_not_share_one_wall_id() {
    let (a, b) = two();
    for scale in [1, 3] {
        let mut f = Frame::default();
        if scale > 1 {
            f.axes.rotate_left(2);
            f.origin = [-13, 12, 14].map(q);
        }
        let mut end = b.level(18, scale);
        let json = end.section.to_string().replace("b1-e1", "stock-e1");
        end.section = parse(&json).unwrap();
        let error = loft(&f, &[a.level(0, scale), end]).err().unwrap();
        assert!(error.contains("ambiguous loft wall identity"), "{error}");
    }
}
