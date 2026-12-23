#[path = "references/stations/mod.rs"]
mod data;
#[path = "references/station_rows.rs"]
mod rows;
use data::{oracle::*, *};
use solidcraft_trivariate::{
    exact::bezier::Q,
    section_patches::regular_section,
    stations::{filleted_path, sweep, Frame, Step},
};
use std::time::Instant;
fn q(i: i64) -> Q {
    Q::from_integer(i.into())
}
fn arc(r: i64, d: i64) -> Step {
    let mut normal = [q(0), q(0)];
    normal[d.unsigned_abs() as usize - 1] = q(d.signum());
    Step::Arc {
        normal,
        radius: q(r),
        half_tan: q(1),
    }
}
fn path(p: &Profile, chain: &[Elbow]) -> Vec<Step> {
    chain
        .iter()
        .flat_map(|&(l, r, n, d)| {
            assert_eq!(n, 1);
            [Step::Line(q(l)), arc(r, d)]
        })
        .chain([Step::Line(q(p.height))])
        .collect()
}
fn verify(
    p: &Profile,
    chain: &[Elbow],
    wide: bool,
    us: &mut u128,
) -> Result<(usize, usize, usize), String> {
    let j = p.recipe();
    let steps = path(p, chain);
    let start = Instant::now();
    let section = regular_section(&j)?;
    let got = sweep(&section, &Frame::default(), &steps, false);
    *us = start.elapsed().as_micros();
    let s = got?;
    if s.body.parents.len() != section.unit_prism().parents.len()
        || s.segment_knots.len() != steps.len() + 1
    {
        return Err("parent propagation".into());
    }
    let m = checked_moments(&s.body, false, |xyz| swept(p, chain, xyz))?;
    if !close(m[0], guldin(p, chain)) {
        return Err("Guldin disagreement".into());
    }
    if wide && !s.within_limit() {
        return Err("quality".into());
    }
    let d = s.body.validate_structure()?;
    Ok((d.parents, d.spans, d.controls))
}
#[test]
#[ignore = "single frozen draw or development"]
fn cohort() {
    let seed = rows::seed().unwrap_or(85);
    let v = [paths(seed, false), paths(seed, true)].concat();
    rows::cases(&v, |i, (p, chain)| {
        let mut us = 0;
        let wide = i >= 50;
        let r = verify(p, chain, wide, &mut us);
        let key = if wide { "wide" } else { "tight" };
        (format!("{key}/{}", i % 50), us, r)
    })
}
#[test]
fn generated_paths() {
    let mut fails = vec![];
    for (i, (p, chain)) in paths(78, true).into_iter().enumerate() {
        if let Err(e) = verify(&p, &chain, true, &mut 0) {
            fails.push((i, e))
        }
    }
    assert!(fails.is_empty(), "{fails:?}");
}
fn block(a: i64) -> solidcraft_trivariate::section_patches::RegularSection {
    regular_section(&sketch(&rect("outer", 0, 0, a, a, None), &[], 8)).unwrap()
}
#[test]
fn near_pole_and_tangency() {
    let f = Frame::default();
    let s = block(5);
    let before = s.unit_prism().to_json();
    assert!(sweep(&s, &f, &[arc(5, 1)], false)
        .unwrap_err()
        .contains("support 5"));
    let just = Step::Arc {
        normal: [q(1), q(0)],
        radius: q(5) + q(1) / q(1000),
        half_tan: q(1),
    };
    assert!(!sweep(&s, &f, &[just], false).unwrap().within_limit());
    assert!(
        sweep(&s, &f, &[arc(7, -1), Step::LineTo([0, 2, 7].map(q))], false)
            .unwrap_err()
            .contains("nontangent")
    );
    assert!(sweep(&s, &f, &[arc(7, 2)], true).is_err());
    assert!(sweep(&s, &f, &[Step::Line(q(-1))], false).is_err());
    assert_eq!(before, s.unit_prism().to_json());
}
#[test]
fn clearance_of_u_return() {
    for scale in [1, 2] {
        let mut f = Frame::default();
        if scale == 2 {
            f.origin = [-7, 3, 1].map(q);
            f.axes.rotate_left(1);
        }
        let s = block(4 * scale);
        let line = |l| Step::Line(q(l * scale));
        let path = |d: i64| {
            [
                line(100),
                arc(15 * scale, 1),
                arc(15 * scale, 1),
                line(28),
                arc(6 * scale, 1),
                line(18 - d),
                arc(6 * scale, -1),
                line(60),
            ]
        };
        for d in [7, 8] {
            let e = sweep(&s, &f, &path(d), false).unwrap_err();
            assert!(e.contains("segments 0 and"), "{e}")
        }
        sweep(&s, &f, &path(9), false).unwrap();
    }
}
#[test]
fn closed_and_non_quadrant() {
    let s = block(3);
    let f = Frame::default();
    let closed = sweep(&s, &f, &vec![arc(7, 1); 4], true).unwrap();
    assert!(closed
        .body
        .boundary_regions
        .iter()
        .all(|b| b.region.axis != 2));
    assert!(close(
        integrate(&closed.body, None).unwrap()[0],
        36. * 7. * std::f64::consts::TAU
    ));
    let pose = Step::Arc {
        normal: [q(3) / q(5), q(-4) / q(5)],
        radius: q(10),
        half_tan: q(1) / q(2),
    };
    let open = sweep(&s, &f, &[pose], false).unwrap();
    assert!(close(
        integrate(&open.body, None).unwrap()[0],
        36. * 10. * 2. * 0.5_f64.atan()
    ));
}
#[test]
fn spine_and_similarity() {
    let mut expected = None;
    for scale in [1, 3] {
        let mut f = Frame::default();
        if scale == 3 {
            f.origin = [-18, 8, 7].map(q);
            f.axes.rotate_left(1);
        }
        let points = [[0, 0, 0], [0, 0, 40], [50, 0, 40], [50, 70, 40]].map(|mut p| {
            if scale == 3 {
                p.rotate_right(1)
            }
            std::array::from_fn(|i| &f.origin[i] + q(scale * p[i]))
        });
        let section = block(4 * scale);
        let path = filleted_path(&f, &points, &[q(11 * scale), q(20 * scale)]).unwrap();
        let b = sweep(&section, &f, &path, false).unwrap();
        let m = integrate(&b.body, None).unwrap();
        if let Some(ref_m) = expected {
            assert!(compare(m, ref_m))
        } else {
            let [v, x, y, z] = m;
            expected = Some([27. * v, 3. * z - 18., 3. * x + 8., 3. * y + 7.]);
        }
        assert!(filleted_path(&f, &points, &[q(50 * scale), q(20 * scale)]).is_err());
    }
}

#[test]
fn exact_spine_outgrows_storage() {
    let mut steps = vec![];
    for i in 0..5 {
        steps.push(Step::Line(q(25)));
        steps.push(Step::Arc {
            normal: [q(if i % 2 == 0 { 1 } else { -1 }), q(0)],
            radius: q(15),
            half_tan: q(12345) / q(23456),
        });
    }
    let s = sweep(&block(5), &Frame::default(), &steps, false).unwrap();
    assert!(s.matrix_error_mm > q(0) && s.matrix_error_mm <= q(1) / q(100000));
    let volume = integrate(&s.body, None).unwrap()[0];
    assert!(close(
        volume,
        500. * (25. + 30. * (12345_f64 / 23456.).atan())
    ));
}

#[path = "regressions/station_lattice.rs"]
mod station_lattice;
