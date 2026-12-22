//! Moving polygon oracle: even/odd ray crossing and signed shoelace,
//! independent of the chosen chords, their midpoints and the control net.
#[path = "references/stations/mod.rs"]
mod data;
use data::{oracle::*, *};
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::parse,
    section_patches::NativeFeature,
    stations::{loft, Frame, Level},
};

type P = [i64; 2];
type Pair = (Vec<P>, Vec<P>);
fn q(i: i64) -> Q {
    Q::from_integer(i.into())
}
fn level(v: &[P], h: i64) -> Level {
    Level {
        height: q(h),
        section: sketch(&poly("stock", v, None), &[], 8),
        shift: 0,
    }
}

fn polygon(a: &[P], b: &[P], t: f64) -> Vec<[f64; 2]> {
    a.iter()
        .zip(b)
        .map(|(x, y)| std::array::from_fn(|k| (1. - t) * x[k] as f64 + t * y[k] as f64))
        .collect()
}
fn area_at(a: &[P], b: &[P], t: f64) -> f64 {
    let p = polygon(a, b, t);
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|([x, y], [u, v])| x * v - u * y)
        .sum::<f64>()
        / 2.
}
fn verify(a: &[P], b: &[P]) {
    let levels = [level(a, 0), level(b, 11)];
    let s = loft(&Frame::default(), &levels).unwrap_or_else(|e| panic!("{a:?}->{b:?}: {e}"));
    let m = checked_moments(&s.body, false, |[x, y, z]| {
        let p = polygon(a, b, z / 11.);
        p.iter()
            .zip(p.iter().cycle().skip(1))
            .filter(|&([u, v], [w, h])| (*v > y) != (*h > y) && x < u + (y - v) * (w - u) / (h - v))
            .count()
            % 2
            == 1
    })
    .unwrap();
    let expected = (area_at(a, b, 0.) + 4. * area_at(a, b, 0.5) + area_at(a, b, 1.)) * 11. / 6.;
    assert!(close(m[0], expected));
    assert_eq!(s.matrix_error_mm, q(0));
    assert_eq!(s.analysis(), "deferred");
    for i in 0..a.len() {
        let id = format!("wall/0/stock-e{i}/stock-e{i}");
        assert!(
            s.body.boundary_regions.iter().any(|r| r.feature == id),
            "missing {id}"
        );
    }
    let mut f = Frame::default();
    f.axes.rotate_left(1);
    f.origin = [5, -3, 19].map(q);
    let scale = |v: &[P]| v.iter().map(|p| p.map(|x| 3 * x)).collect::<Vec<_>>();
    let t = loft(&f, &[level(&scale(a), 0), level(&scale(b), 33)]).unwrap();
    assert_eq!(s.within_limit(), t.within_limit());
    assert_eq!(s.body.interfaces, t.body.interfaces);
    assert!(compare(
        integrate(&t.body, None).unwrap(),
        [27. * m[0], 3. * m[3] + 5., 3. * m[1] - 3., 3. * m[2] + 19.]
    ));
}

fn cases() -> Vec<Pair> {
    vec![
        (
            vec![[0, 0], [20, 0], [20, 16], [0, 16]],
            vec![[1, -1], [19, -1], [16, 18], [3, 18]],
        ),
        (
            vec![[0, 0], [12, 0], [18, 10], [12, 20], [0, 20], [-6, 10]],
            vec![[1, -1], [13, 1], [19, 12], [10, 21], [-2, 17], [-5, 9]],
        ),
        (
            vec![[0, 0], [16, 0], [16, 7], [6, 7], [6, 19], [0, 19]],
            vec![[0, 0], [20, 0], [20, 5], [8, 5], [8, 15], [0, 15]],
        ),
        (
            vec![[0, 0], [14, 0], [20, 11], [8, 17], [-5, 10]],
            vec![[0, 0], [16, 0], [18, 10], [8, 19], [-5, 13]],
        ),
        (
            vec![
                [0, 0],
                [18, 0],
                [18, 19],
                [13, 19],
                [13, 5],
                [5, 5],
                [5, 19],
                [0, 19],
            ],
            vec![
                [0, 0],
                [20, 0],
                [20, 17],
                [14, 17],
                [14, 6],
                [4, 6],
                [4, 17],
                [0, 17],
            ],
        ),
    ]
}
#[test]
fn named_and_generated() {
    let mut seed = 0x78903abc_u64;
    let mut draws = std::collections::BTreeSet::new();
    for (a, b) in cases() {
        verify(&a, &b);
        for round in 0..10 {
            let mut next = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                ((seed >> 32) % 5) as i64 - 2
            };
            let mut v = b.clone();
            for p in &mut v {
                p[0] += next();
                p[1] += next();
            }
            // Avoid narrowing the returns; use a common rational shear on
            // nonconvex contours instead of independent corner jitter.
            if (0..a.len()).any(|i| {
                let [u, v] = a[i];
                let [x, y] = a[(i + 1) % a.len()];
                let [s, t] = a[(i + 2) % a.len()];
                (x - u) * (t - v) < (y - v) * (s - u)
            }) {
                let (dx, dy) = (5 * round + next(), next());
                v = b
                    .iter()
                    .map(|&[x, y]| [2 * x + y + dx, 2 * y + dy])
                    .collect();
            }
            assert!(draws.insert((a.clone(), v.clone())));
            verify(&a, &v);
        }
    }
    assert_eq!(draws.len(), 50);
}
#[test]
fn ordered_correspondence_and_multilevel() {
    let (a, b) = &cases()[1];
    let expected = loft(&Frame::default(), &[level(a, 0), level(b, 12)]).unwrap();
    let mut moved = b.clone();
    moved.rotate_left(1);
    let mut top = level(&moved, 12);
    top.shift = b.len() - 1;
    let got = loft(&Frame::default(), &[level(a, 0), top.clone()]).unwrap();
    assert_eq!(expected.body.parents, got.body.parents);
    let mut reversed = b.clone();
    reversed[1..].reverse();
    let other = loft(&Frame::default(), &[level(a, 0), level(&reversed, 12)]).unwrap();
    assert_eq!(expected.body.parents, other.body.parents);
    let triple = loft(&Frame::default(), &[level(a, 0), top.clone(), level(a, 24)]).unwrap();
    assert!(triple.body.parents.iter().all(|p| p.shape[2] == 3));
    assert!(close(
        integrate(&triple.body, None).unwrap()[0],
        2. * integrate(&expected.body, None).unwrap()[0]
    ));
    top.shift += 1;
    assert!(loft(&Frame::default(), &[level(a, 0), top]).is_err());
}
fn design(a: &[P], b: &[P], h: i64) -> solidcraft_trivariate::json::Json {
    let (x, y) = (level(a, 0), level(b, h));
    parse(&format!(r#"{{"schema":"station_solid_v1","frame":null,"law":{{"kind":"loft","levels":[{{"height":0,"shift":0,"section":{}}},{{"height":{h},"shift":0,"section":{}}}]}}}}"#,x.section,y.section)).unwrap()
}
#[test]
fn replay_step_and_atomic_rejections() {
    for (a, b) in cases() {
        let mut f = NativeFeature::compile_station("body".into(), design(&a, &b, 10)).unwrap();
        let text = f.revision().0;
        let reopened = NativeFeature::from_json(&parse(&text).unwrap()).unwrap();
        assert_eq!(reopened.revision().0, text);
        let step = reopened.export_feature_step().unwrap();
        if std::env::var_os("STATION_OCCT").is_some() {
            assert!(compare(
                integrate(f.body(), None).unwrap(),
                readback(&step).unwrap()
            ));
        }
        f.edit_station(design(&a, &b, 11)).unwrap();
        let bytes = f.revision();
        let inverted = a.iter().map(|p| p.map(|x| -2 * x)).collect::<Vec<_>>();
        // Both ends are simple CCW. Everything collapses at height 1/3.
        assert!(f.edit_station(design(&a, &inverted, 11)).is_err());
        assert_eq!(f.revision(), bytes);
        assert!(loft(&Frame::default(), &[level(&a, 0), level(&b[1..], 10)]).is_err());
    }
}
