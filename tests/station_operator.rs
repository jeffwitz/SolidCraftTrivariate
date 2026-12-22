#[path = "references/stations/mod.rs"]
mod data;
#[path = "references/station_rows.rs"]
mod rows;
use data::{oracle::*, *};
use solidcraft_trivariate::{
    exact::bezier::Q,
    revolution::revolve,
    section_patches::{native_body_rings, regular_section},
    stations::{build, Frame, Law},
};
use std::time::Instant;
fn q(i: i64) -> Q {
    Q::from_integer(i.into())
}
fn laws(p: &Profile) -> [Law; 2] {
    [
        Law::Line(q(p.height)),
        Law::Turn {
            axis: 1,
            offset: q(-p.offset),
            quarters: p.quarters,
        },
    ]
}
fn verify(p: &Profile, us: &mut u128) -> Result<(usize, usize, usize), String> {
    let j = p.recipe();
    let a = Instant::now();
    let s = regular_section(&j)?;
    let [line, turn] = laws(p).map(|law| build(&s, &Frame::default(), law));
    *us = a.elapsed().as_micros();
    let (line, turn) = (line?, turn?);
    let old = native_body_rings(&j)?;
    let (other, trim) = revolve(&j, 1, q(-p.offset), 90 * p.quarters)?;
    if trim != q(0) {
        return Err("inexact witness".into());
    }
    let v = integrate(&line.body, Some(&j))?;
    let m = |b| checked_moments(b, false, |xyz| turned(p, xyz));
    let w = m(&turn.body)?;
    if !compare(v, integrate(&old, Some(&j))?)
        || !compare(w, m(&other)?)
        || !close(v[0], p.area() * p.height as f64)
        || !close(w[0], revolution(p))
    {
        return Err("witness disagreement".into());
    }
    let mut sum = (0, 0, 0);
    for solid in [line, turn] {
        let b = solid.body;
        let d = b.validate_structure()?;
        b.validate_interface_orientation()?;
        if d.parents != s.unit_prism().parents.len() {
            return Err("parent propagation".into());
        }
        sum.0 += d.parents;
        sum.1 += d.spans;
        sum.2 += d.controls;
    }
    Ok(sum)
}
#[test]
fn witnesses() {
    for p in profiles(21) {
        verify(&p, &mut 0).unwrap_or_else(|e| panic!("{p:?}: {e}"));
    }
}
#[test]
fn moved_frame_and_scale() {
    for mut p in profiles(38).into_iter().take(6) {
        let s = regular_section(&p.recipe()).unwrap();
        let orig = laws(&p).map(|l| build(&s, &Frame::default(), l).unwrap());
        let t = [23, -36, 11];
        let mut f = Frame::default();
        f.origin = t.map(q);
        f.axes.rotate_left(1);
        p.a *= 2;
        p.b *= 2;
        p.hole *= 2;
        p.height *= 2;
        p.offset *= 2;
        let j = p.recipe();
        let s = regular_section(&j).unwrap();
        for (b, law) in orig.into_iter().zip(laws(&p)) {
            let c = build(&s, &f, law).unwrap();
            let [v, x, y, z] = integrate(&b.body, None).unwrap();
            assert!(compare(
                integrate(&c.body, None).unwrap(),
                [v * 8., 2. * z + 23., 2. * x - 36., 2. * y + 11.]
            ));
            assert_eq!(b.within_limit(), c.within_limit());
            assert_eq!(b.body.parents.len(), c.body.parents.len());
        }
    }
}
#[test]
fn invalid_law_or_frame_is_atomic() {
    let p = &profiles(6)[0];
    let s = regular_section(&p.recipe()).unwrap();
    let before = s.unit_prism().to_json();
    let mut f = Frame::default();
    for l in [
        Law::Line(q(0)),
        Law::Turn {
            axis: 1,
            offset: q(p.a),
            quarters: 1,
        },
        Law::Turn {
            axis: 0,
            offset: q(0),
            quarters: 3,
        },
        Law::Turn {
            axis: 2,
            offset: q(0),
            quarters: 1,
        },
        Law::Turn {
            axis: 0,
            offset: q(50),
            quarters: 5,
        },
    ] {
        assert!(build(&s, &f, l).is_err());
    }
    f.axes.swap(0, 1);
    assert!(build(&s, &f, Law::Line(q(1))).is_err());
    assert_eq!(before, s.unit_prism().to_json());
}
#[test]
#[ignore = "single frozen draw or development"]
fn cohort() {
    rows::cases(&profiles(rows::seed().unwrap_or(85)), |i, p| {
        let mut us = 0;
        let r = verify(p, &mut us);
        (format!("pair/{i}"), us, r)
    });
}
