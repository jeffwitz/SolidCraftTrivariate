//! First-hit regions for a non-axial direction. No desired exit or cut
//! parameters enter the constructor. Audit the reloaded native maps.
#[allow(dead_code)]
#[path = "references/side_exit_moments.rs"]
mod moments;
#[path = "counterexamples/vertex_exit.rs"]
mod refusal;
#[path = "regressions/first_hit_replay.rs"]
mod replay;
#[allow(dead_code)]
#[path = "references/side_exit.rs"]
mod source;
#[path = "references/vertex_traces.rs"]
mod traces;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    json::parse,
    nurbs_body::NurbsBody,
    section_patches::side_exit::{Certified, Exit},
    tolerance::approx_mm,
};
use source::*;
const CUBE: [i64; 3] = [60; 3];
const CENTRAL: [i64; 3] = [-1, -1, 2];
fn audit(part: &Sketch, p: Placement, size: [i64; 3], v: [i64; 3], s: &Certified, hits: &[usize]) {
    let exit = match hits {
        [2] => Exit::Opposite,
        [_] => Exit::Side,
        [_, _] => Exit::AcrossEdge,
        [_, _, _] => Exit::AcrossVertex,
        _ => unreachable!(),
    };
    assert_eq!(s.exit(), exit);
    let saved = s.body().to_json().to_string();
    let b = NurbsBody::from_json(&parse(&saved).unwrap()).unwrap();
    assert_eq!(&b, s.body());
    assert_eq!(saved, b.to_json().to_string());
    let count = b.validate_structure().unwrap().spans;
    b.validate_interface_orientation().unwrap();
    assert_eq!(s.bounds().len(), count);
    for cell in s.bounds() {
        assert!(cell.det_lower > q(0) && cell.kappa2_squared_upper <= q(50 * 50));
    }
    let err = s.deviation().to_f64().unwrap();
    assert!(err >= 0. && err <= approx_mm());
    traces::verify(part, p, size, v, &b, s.deviation(), hits);
    let actual = moments::body_moments(&b);
    let expected = if hits.len() == 3 {
        moments::vertex_moments(part, p, size, v)
    } else {
        moments::diagram_moments(part, p, size, v)
    };
    // The symmetric difference in the sketch fits in a tube of radius
    // err about the source. Bound each arc length by its axis variations
    // (at most degree crossings per level) and use the full box height.
    let length = part
        .arcs
        .iter()
        .map(|curve| {
            (0..2)
                .map(|i| {
                    let mut a = f64::INFINITY;
                    let mut b = f64::NEG_INFINITY;
                    for c in &curve.controls {
                        let f = c[i] as f64 / c[2] as f64;
                        a = a.min(f);
                        b = b.max(f);
                    }
                    (b - a) * curve.degree as f64
                })
                .sum::<f64>()
        })
        .sum::<f64>()
        * p.scale as f64;
    let dv = (2. * length * err + std::f64::consts::PI * err * err) * (size[2] * p.scale) as f64;
    let diag = (size.map(|x| x * x).iter().sum::<i64>() as f64).sqrt() * p.scale as f64;
    for (i, (a, r)) in actual.into_iter().zip(expected).enumerate() {
        let diff = if i == 0 { dv } else { diag * dv / actual[0] };
        assert!(
            (a - r).abs() <= diff + 1e-9 * if i == 0 { r } else { diag },
            "{a} vs {r}, envelope {diff}"
        );
    }
}
fn invariant(part: &Sketch, size: [i64; 3], v: [i64; 3]) {
    check(part, size, v, &[0, 1, 2]);
}
fn check(part: &Sketch, size: [i64; 3], v: [i64; 3], hits: &[usize]) {
    let build = |p| {
        part.spatial(p, size, v.map(q))
            .unwrap_or_else(|e| panic!("{} {v:?}: {e}", part.name))
    };
    let base = build(BASE);
    audit(part, BASE, size, v, &base, hits);
    for p in PLACEMENTS.into_iter().skip(1) {
        let s = build(p);
        assert_eq!(*s.deviation(), base.deviation() * q(p.scale));
        assert_eq!(base.body().interfaces, s.body().interfaces);
        assert_eq!(base.bounds().len(), s.bounds().len());
        for (x, y) in base.bounds().iter().zip(s.bounds()) {
            assert_eq!(&x.det_lower * q(p.scale.pow(3)), y.det_lower);
            assert_eq!(x.kappa2_squared_upper, y.kappa2_squared_upper);
        }
        audit(part, p, size, v, &s, hits);
    }
}
#[test]
fn one_spline_and_direction_magnitude() {
    let part = freeform();
    let joined = part.single_spline();
    let first = part.spatial(BASE, CUBE, CENTRAL.map(q)).unwrap();
    let other = joined
        .spatial(BASE, CUBE, CENTRAL.map(|n| q(n) * q(7) / q(9)))
        .unwrap();
    assert_eq!(first.body().parents, other.body().parents);
    assert_eq!(first.body().interfaces, other.body().interfaces);
    assert_eq!(first.bounds(), other.bounds());
    assert_eq!(first.deviation(), other.deviation());
    println!(
        "freeform: {:?}; {} links, bounds (mm): {}, native {:?}, reference {:?}",
        first.body().validate_structure().unwrap(),
        first.body().interfaces.len(),
        first.deviation().to_f64().unwrap(),
        moments::body_moments(first.body()),
        moments::vertex_moments(&part, BASE, CUBE, CENTRAL)
    );
}
#[test]
fn vector_alone_selects_the_exit() {
    let mut part = freeform().single_spline();
    for (v, want) in [
        ([-4, 0, 3], Exit::Side),
        ([-1, 0, 2], Exit::AcrossEdge),
        ([-1, -1, 2], Exit::AcrossVertex),
        ([-1, 0, 6], Exit::Opposite),
    ] {
        let s = part.spatial(BASE, CUBE, v.map(q)).unwrap();
        assert_eq!(s.exit(), want);
        if v[1] == 0 {
            part.slope = -q(v[2]) / q(v[0]);
            let planar = part.oblique(BASE).unwrap();
            assert_eq!(s.body(), planar.body());
            assert_eq!(s.bounds(), planar.bounds());
        }
    }
}

#[test]
fn named_invariance() {
    for part in [freeform(), round(), oval()] {
        invariant(&part, CUBE, CENTRAL);
    }
}
#[test]
fn exact_conic() {
    let part = round();
    let size = [60, 70, 60];
    let v = [-3, 4, 6];
    let s = part.spatial(BASE, size, v.map(q)).unwrap();
    assert_eq!(s.deviation(), &q(0));
    invariant(&part, size, v);
}
#[test]
fn vary_direction() {
    for v in [
        [-9, -11, 20],
        [-10, -9, 20],
        [11, -10, 20],
        [1, 1, 2],
        [-1, 1, 2],
    ] {
        invariant(&freeform(), CUBE, v);
    }
}
#[test]
#[ignore = "50 generated sketches in five placements"]
fn generated_invariance() {
    let cases = generated().collect::<Vec<_>>();
    assert_eq!(cases.len(), 50);
    std::thread::scope(|scope| {
        for (i, chunk) in cases.chunks(9).enumerate() {
            scope.spawn(move || {
                for (j, p) in chunk.iter().enumerate() {
                    let k = i * 9 + j;
                    let v = [
                        if k % 2 == 0 { 1 } else { -1 },
                        if k % 4 > 1 { 1 } else { -1 },
                        2,
                    ];
                    println!("case {k}: {v:?}");
                    invariant(p, CUBE, v);
                }
            });
        }
    });
}
fn readback(dir: &str, label: &str, solid: Certified, direct: bool) {
    use std::{fs, path::Path, process::Command};
    let dir = Path::new(dir);
    fs::create_dir_all(dir).unwrap();
    let json = dir.join(format!("{label}.json"));
    fs::write(&json, solid.body().to_json().to_string()).unwrap();
    let parsed = NurbsBody::from_json(&parse(&fs::read_to_string(json).unwrap()).unwrap()).unwrap();
    let file = dir.join(format!("{label}.step"));
    let step = if direct {
        parsed.export_step_split_edges()
    } else {
        parsed.export_step()
    };
    fs::write(&file, step.unwrap()).unwrap();
    assert_eq!(&parsed, solid.body());
    let output = Command::new(std::env::var_os("SCT_SWEEP_OCCT").unwrap())
        .arg(&file)
        .output()
        .unwrap();
    assert!(output.status.success(), "{label}: {output:?}");
    let raw = String::from_utf8(output.stdout).unwrap();
    let read = raw
        .split_whitespace()
        .map(|n| n.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    println!("{label}: {}", raw.trim());
    moments::check_moments(read.try_into().unwrap(), moments::body_moments(&parsed));
}
#[test]
#[ignore = "requires independent Open CASCADE reader SCT_SWEEP_OCCT"]
fn occt_step() {
    for (i, p) in PLACEMENTS.into_iter().enumerate() {
        for part in [freeform(), oval(), round()] {
            let solid = part.spatial(p, CUBE, CENTRAL.map(q)).unwrap();
            readback(
                "build/vertex-exit-cases",
                &format!("{}-{i}", part.name),
                solid,
                false,
            );
        }
    }
}

// Expected exit axes are independent of the kernel. At depth 60 the
// absolute lateral displacements are (10,10), (75,15) or (30,10) mm
// up to exchange; with equal unit drift a downstream side always wins.
const DRIFT: [([i64; 3], &[usize]); 6] = [
    ([-1, -1, 6], &[2]),
    ([-5, -1, 4], &[0]),
    ([-1, -5, 4], &[1]),
    ([-3, -1, 6], &[0, 2]),
    ([-1, -3, 6], &[1, 2]),
    ([-1, -1, 1], &[0, 1]),
];
#[test]
fn freeform_first_hit_diagram() {
    for (v, hits) in DRIFT {
        check(&freeform(), CUBE, v, hits);
    }
}
#[test]
#[ignore = "50 spatial diagrams in five placements"]
fn generated_drift() {
    let cases = generated().collect::<Vec<_>>();
    assert_eq!(cases.len(), 50);
    std::thread::scope(|scope| {
        for (i, (v, hits)) in DRIFT.into_iter().enumerate() {
            let cases = &cases;
            scope.spawn(move || {
                for k in (i..cases.len()).step_by(DRIFT.len()) {
                    println!("drift {k}: {v:?}");
                    check(&cases[k], CUBE, v, hits);
                }
            });
        }
    });
}

#[test]
fn mixed_sign_chord_and_opposite() {
    check(&freeform(), CUBE, [5, -6, 4], &[0, 1]);
    check(&round(), CUBE, [1, 3, 6], &[1, 2]);
    check(&round(), CUBE, [-5, 1, 4], &[0]);
    check(&freeform(), CUBE, [1, 1, 8], &[2]);
}

#[test]
#[ignore = "requires independent Open CASCADE reader SCT_SWEEP_OCCT"]
fn occt_direct_drift() {
    // Direct presentation does not propagate temporary knots across the
    // whole volume. In particular a skew side/side chord can overflow that
    // temporary representation after a change of scale.
    for (i, p) in PLACEMENTS.into_iter().enumerate() {
        let directions = DRIFT.iter().map(|&(v, _)| v).chain([[5, -6, 4]]);
        for (j, v) in directions.enumerate() {
            let solid = freeform()
                .single_spline()
                .spatial(p, CUBE, v.map(q))
                .unwrap();
            readback(
                "build/first-hit-cases",
                &format!("drift-{j}-{i}"),
                solid,
                true,
            );
        }
    }
}
