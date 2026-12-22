#[path = "references/stations/mod.rs"]
mod data;
#[path = "references/station_rows.rs"]
mod rows;
use data::{oracle::*, *};
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::Json,
    stations::{loft, Frame, Level},
};
use std::time::Instant;
fn q(i: i64) -> Q {
    Q::from_integer(i.into())
}
fn levels(sections: &[(i64, Json)]) -> Vec<Level> {
    sections
        .iter()
        .map(|(z, j)| Level {
            height: q(*z),
            section: j.clone(),
            shift: 0,
        })
        .collect()
}
fn verify(a: &Loft, us: &mut u128) -> Result<(usize, usize, usize), String> {
    let v = levels(&a.sections);
    let start = Instant::now();
    let got = loft(&Frame::default(), &v);
    *us = start.elapsed().as_micros();
    let s = got?;
    let [(z0, j), (z1, k)] = a.sections.as_slice() else {
        panic!()
    };
    let m = checked_moments(&s.body, false, |[x, y, z]| {
        let t = (z - *z0 as f64) / (*z1 - *z0) as f64;
        (0.0..=1.).contains(&t) && moving_slots(j, k, t, [x, y])
    })?;
    if !close(m[0], a.volume) {
        return Err(format!("Simpson disagreement: {} vs {}", m[0], a.volume));
    }
    if !s.within_limit() {
        return Err("quality".into());
    }
    let d = s.body.validate_structure()?;
    Ok((d.parents, d.spans, d.controls))
}
#[test]
fn moving_holes() {
    let mut passed = 0;
    for (i, p) in lofts(11, false).iter().enumerate() {
        match verify(p, &mut 0) {
            Ok(_) => passed += 1,
            Err(e) => eprintln!("development {i}: {e}"),
        }
    }
    assert_eq!(passed, 50);
}
#[test]
fn named() {
    for (i, p) in named_lofts().iter().enumerate() {
        named_check(p, &mut 0).unwrap_or_else(|e| panic!("named {i}: {e}"));
    }
}
#[test]
fn forced_correspondence_and_atomic_refusals() {
    let j = sketch(&rect("stock", 0, 0, 9, 9, None), &[], 8);
    let mut l = levels(&[(0, j.clone()), (10, j)]);
    l[1].shift = 1;
    let s = loft(&Frame::default(), &l).unwrap();
    let before = s.body.to_json();
    assert!(close(integrate(&s.body, None).unwrap()[0], 2160.));
    l[1].shift = 2;
    assert!(loft(&Frame::default(), &l).is_err());
    l[1].shift = 0;
    for z in [0, -5] {
        l[1].height = q(z);
        assert!(loft(&Frame::default(), &l).is_err())
    }
    l[1].height = q(10);
    l[1].section = grid(4, 1, 1);
    assert!(loft(&Frame::default(), &l).is_err());
    assert_eq!(before, s.body.to_json());
}
#[test]
fn several_levels() {
    let mut l = levels(&named_lofts()[3]);
    let mut top = l[0].clone();
    top.height = q(20);
    l.push(top);
    let s = loft(&Frame::default(), &l).unwrap();
    assert!(s.body.parents.iter().all(|p| p.shape[2] == 3));
    assert_eq!(s.segment_knots.len(), 3);
    assert!(close(integrate(&s.body, None).unwrap()[3], 10.));
}

#[test]
fn transfer_affine_and_deformed_triangles() {
    let base = [[0, 0], [11, 0], [3, 7]];
    let tri = |a: [[i64; 2]; 3]| sketch(&poly("s", &a, None), &[], 8);
    let mut levels = levels(&[
        (0, tri(base)),
        (16, tri(base.map(|[x, y]| [2 * x - 5, 3 * y + 4]))),
    ]);
    let s = loft(&Frame::default(), &levels).unwrap();
    assert_eq!(s.body.parents.len(), 3);
    assert!(close(
        integrate(&s.body, None).unwrap()[0],
        16. * 38.5 * (1. + 4. * 3. + 6.) / 6.
    ));
    levels[1].section = tri([[0, 0], [11, 0], [2, 7]]);
    let changed = loft(&Frame::default(), &levels).unwrap();
    assert!(close(
        integrate(&changed.body, None).unwrap()[0],
        16. * 38.5
    ));
    levels[1].section = tri([[0, 0], [-11, 0], [-3, -7]]);
    assert!(loft(&Frame::default(), &levels).is_err());
}
// Green's theorem on the two prescribed end rails, independent of all
// interior charts. A line and an arc contribute integral arc x d(line).
fn mid_area(a: &Json, b: &Json) -> f64 {
    let size = |j: &Json| -> (f64, f64, bool) {
        let xy = |p: &Json, k: usize| p.items().unwrap()[k].number::<f64>().unwrap();
        if let Ok(v) = j.field("vertices") {
            let v = v.items().unwrap();
            let h = |k| (xy(&v[2], k) - xy(&v[0], k)) / 2.;
            (h(0), h(1), false)
        } else {
            let v = j.field("nurbs_entities").unwrap().items().unwrap()[0]
                .field("controls")
                .unwrap()
                .items()
                .unwrap();
            let r = xy(&v[0], 0) / xy(&v[0], 2) - xy(&v[2], 0) / xy(&v[2], 2);
            (r, r, true)
        }
    };
    let mid = |j: &Json, k: &Json| {
        let (a, b, c) = size(j);
        let (d, e, f) = size(k);
        use std::f64::consts::PI;
        match (c, f) {
            (false, false) => (a + d) * (b + e),
            (true, true) => PI * ((a + d) / 2.).powi(2),
            _ => {
                let (x, y, r) = if c { (d, e, a) } else { (a, b, d) };
                let mean = (20. * (PI / 2. - 1.) + 21. * 2_f64.ln()) / 29.;
                x * y + PI * r * r / 4. + (x + y) * r * mean
            }
        }
    };
    mid(a.field("outer").unwrap(), b.field("outer").unwrap())
        - a.field("operations")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .zip(b.field("operations").unwrap().items().unwrap())
            .map(|(x, y)| mid(x, y))
            .sum::<f64>()
}
fn named_check(p: &[(i64, Json)], us: &mut u128) -> Result<(usize, usize, usize), String> {
    let l = levels(p);
    let start = Instant::now();
    let got = loft(&Frame::default(), &l);
    *us = start.elapsed().as_micros();
    let s = got?;
    let (a, b) = (&p[0].1, &p[1].1);
    let v = (p[1].0 - p[0].0) as f64 * (area(a) + 4. * mid_area(a, b) + area(b)) / 6.;
    if !close(integrate(&s.body, None)?[0], v) {
        return Err("named Simpson disagreement".into());
    }
    if !s.within_limit() {
        return Err("quality".into());
    }
    let d = s.body.validate_structure()?;
    Ok((d.parents, d.spans, d.controls))
}
fn doubled(j: &Json) -> Json {
    let mut j = j.clone();
    let mul = |x: &mut Json| {
        let pts = if x.field("vertices").is_ok() {
            fields(x).get_mut("vertices").unwrap()
        } else {
            let ent = &mut array(fields(x).get_mut("nurbs_entities").unwrap())[0];
            fields(ent).get_mut("controls").unwrap()
        };
        for p in array(pts) {
            for v in &mut array(p)[..2] {
                *v = Json::Number((v.number::<i64>().unwrap() * 2).to_string())
            }
        }
    };
    mul(fields(&mut j).get_mut("outer").unwrap());
    for op in array(fields(&mut j).get_mut("operations").unwrap()) {
        mul(op)
    }
    j
}
#[test]
fn similarity() {
    for input in named_lofts()
        .into_iter()
        .chain(lofts(2, false).into_iter().take(3).map(|p| p.sections))
    {
        let mut f = Frame::default();
        f.axes.rotate_left(1);
        f.origin = [11, 2, -3].map(q);
        let mut v = levels(&input);
        let b = loft(&Frame::default(), &v).unwrap();
        for l in &mut v {
            l.section = doubled(&l.section);
            l.height *= q(2)
        }
        let c = loft(&f, &v).unwrap();
        let [v, x, y, z] = integrate(&b.body, None).unwrap();
        assert!(compare(
            integrate(&c.body, None).unwrap(),
            [v * 8., 2. * z + 11., 2. * x + 2., 2. * y - 3.]
        ));
        assert_eq!(c.within_limit(), b.within_limit());
    }
}
#[test]
#[ignore = "single frozen draw or development"]
fn cohort() {
    let seed = rows::seed().unwrap_or(85);
    let named = named_lofts();
    let cases = lofts(seed, false)
        .into_iter()
        .chain(lofts(seed, true))
        .collect::<Vec<_>>();
    rows::cases(
        &(0..cases.len() + named.len()).collect::<Vec<_>>(),
        |i, _| {
            let mut us = 0;
            if i < cases.len() {
                let r = verify(&cases[i], &mut us);
                let key = if i < 50 { "moderate" } else { "strong" };
                (format!("{key}/{}", i % 50), us, r)
            } else {
                let j = i - cases.len();
                let r = named_check(&named[j], &mut us);
                (format!("named/{j}"), us, r)
            }
        },
    );
}
