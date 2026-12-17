//! Engineering checks. No identification of parametric and physical jets.
use super::*;
use solidcraft_trivariate::section_patches::mixed_sweep::post::jets::{Path, Sample, Space};
use std::array::from_fn;
type X = [f64; 3];

const ZERO: X = [0.; 3];
// Dimensionless controls and a path with both parameter velocities bounded by 1.
const LIMIT: X = [1e-10, 1e-8, 1e-7];
fn at_face(k: Kind, axis: usize, high: bool, [u, v]: [f64; 2]) -> X {
    let side = f64::from(high);
    match k {
        Kind::Hex => [[side, u, v], [u, side, v], [u, v, side]][axis],
        Kind::Prism { right } => {
            let t = if right { 1. - u } else { u };
            if axis == 0 {
                [1., t, v]
            } else {
                assert_eq!(axis, 1);
                [t, if high != right { t } else { 0. }, v]
            }
        }
    }
}

fn det([a, b, c]: [X; 3]) -> f64 {
    (0..3)
        .map(|i| a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3]))
        .sum()
}
fn solve(j: [X; 3], rhs: X) -> X {
    assert_ne!(det(j), 0.);
    from_fn(|i| {
        let mut p = j;
        p[i] = rhs;
        det(p) / det(j)
    })
}

fn sample(s: &Space, i: usize, at: X, first: X, second: X) -> Sample {
    s.sample(i, Path { at, first, second }).unwrap()
}
fn columns(s: &Space, i: usize, at: X) -> [X; 3] {
    from_fn(|k| {
        let mut d = ZERO;
        d[k] = 1.;
        sample(s, i, at, d, ZERO).reference.first
    })
}

// Six straight paths in space span the gradient and the symmetric Hessian.
// Pull the same physical velocity and zero acceleration back on each side.
fn compare(space: &Space, ids: [usize; 2], uv: [X; 2]) -> X {
    let jac: [_; 2] = from_fn(|i| columns(space, ids[i], uv[i]));
    let mut err = ZERO;
    for dir in [
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [1., 1., 0.],
        [1., 0., 1.],
        [0., 1., 1.],
    ] {
        let mut v = jac.map(|j| solve(j, dir));
        let m = v.iter().flatten().map(|x| x.abs()).fold(0., f64::max);
        for x in v.iter_mut().flatten() {
            *x /= m;
        }
        let mut diff = BTreeMap::new();
        for k in 0..2 {
            let on_line = sample(space, ids[k], uv[k], v[k], ZERO);
            let accel = solve(jac[k], on_line.reference.second.map(|x| -x));
            let out = sample(space, ids[k], uv[k], v[k], accel);
            for (id, w) in out.row {
                let sum = diff.entry(id).or_insert(ZERO);
                for j in 0..3 {
                    sum[j] += if k == 0 { w[j] } else { -w[j] };
                }
            }
        }
        for r in diff.values() {
            for k in 0..3 {
                assert!(r[k].is_finite());
                err[k] = err[k].max(r[k].abs());
            }
        }
    }
    err
}

// A quadratic xy has polarized coefficients (x_i y_j + y_i x_j)/2
// at a tetrahedron's edge controls. This also probes mixed derivatives.
fn quadratic(space: &Space, out: &Sample) {
    let mut result = ZERO;
    for &(id, w) in &out.row {
        let k = id / 10 * 10;
        let corners = [0, 4, 7, 9].map(|j| space.controls()[k + j]);
        let (a, b) = [
            (0, 0),
            (0, 1),
            (0, 2),
            (0, 3),
            (1, 1),
            (1, 2),
            (1, 3),
            (2, 2),
            (2, 3),
            (3, 3),
        ][id % 10];
        let val = (corners[a][0] * corners[b][1] + corners[b][0] * corners[a][1]) / 2.;
        for i in 0..3 {
            result[i] += val * w[i];
        }
    }
    let Path {
        at: [x, y, _],
        first: [dx, dy, _],
        second: [a, b, _],
    } = out.reference;
    for (i, p) in [x * y, dx * y + x * dy, a * y + 2. * dx * dy + x * b]
        .into_iter()
        .enumerate()
    {
        let scale = space
            .controls()
            .iter()
            .step_by(10)
            .fold(1_f64, |m, v| m.max(v[0].abs()).max(v[1].abs()));
        assert!((result[i] - p).abs() <= LIMIT[i] * (scale * scale + 1.));
    }
}
fn check_corners(space: &Space, i: usize, kind: Kind) {
    for s in [0., 1.] {
        for r in [0., 1.] {
            if kind != Kind::Hex && r > s {
                continue;
            }
            for z in [0., 1.] {
                let out = sample(space, i, [s, r, z], ZERO, ZERO);
                let active: BTreeSet<_> = out
                    .row
                    .iter()
                    .filter(|v| v.1[0] > 1e-14)
                    .map(|p| p.0 / 10)
                    .collect();
                assert_eq!(active.len(), 1);
            }
        }
    }
}
pub(super) fn check(s: &Spline, full: bool) -> Space {
    let space = Space::new(s).unwrap();
    let mut support = vec![0usize; space.controls().len()];
    let mut errors = ZERO;
    for (i, e) in s.elements.iter().enumerate() {
        let q = [0.625, 0.25, 0.375];
        let out = sample(&space, i, q, [0.25, -0.5, 0.75], [0.2, 0.3, 0.5]);
        assert_eq!(out.row.len(), if e.kind == Kind::Hex { 80 } else { 60 });
        quadratic(&space, &out);
        if full {
            check_corners(&space, i, e.kind);
        }
        let mut sum = ZERO;
        let mut position = [ZERO; 3];
        for (j, w) in out.row {
            assert!(w[0] >= -1e-13);
            support[j] += 1;
            for k in 0..3 {
                sum[k] += w[k];
                for t in 0..3 {
                    position[k][t] += w[k] * space.controls()[j][t];
                }
            }
        }
        for (k, x) in [out.reference.at, out.reference.first, out.reference.second]
            .iter()
            .enumerate()
        {
            assert!((sum[k] - f64::from(k == 0)).abs() <= LIMIT[k], "{sum:?}");
            for d in 0..3 {
                assert!(
                    (position[k][d] - x[d]).abs() <= LIMIT[k] * (1. + x[d].abs()),
                    "{i} {k} {position:?} {x:?}"
                );
            }
        }
    }
    assert!(!support.contains(&0));
    for (n, f) in s.faces.iter().enumerate() {
        for p in [[0.375, 0.625], [0.75, 0.25]]
            .into_iter()
            .take(if full { 2 } else { 1 })
        {
            let t = from_fn(|i| at_face(s.elements[f.pair[i]].kind, f.axis, i == 0, p));
            let err = compare(&space, f.pair, t);
            for k in 0..3 {
                errors[k] = errors[k].max(err[k]);
                assert!(
                    err[k] <= LIMIT[k],
                    "face {n} {:?} axis {} {t:?} {err:?}",
                    f.pair,
                    f.axis
                );
            }
        }
    }
    eprintln!(
        "jet check n={} joins={} active={} support={} max={errors:?}",
        s.elements.len(),
        s.faces.len(),
        support.len(),
        support.iter().max().unwrap()
    );
    space
}

#[test]
fn joins() {
    let doc = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let req = request(doc.field("side").unwrap().clone(), -25, 40);
    for r in [None, Some(q(2))] {
        let s = plan(base, &req, r)
            .unwrap()
            .prepare(4096)
            .unwrap()
            .extract()
            .unwrap();
        check(&s, true);
    }
    for turn in [false, true] {
        let (b, r, _) = fixture(1, 2, turn, 31, true);
        let s = plan(&b, &r, None)
            .unwrap()
            .prepare(4096)
            .unwrap()
            .extract()
            .unwrap();
        check(&s, true);
    }
}
#[test]
#[ignore = "T3 mixed vertex stars"]
fn generated() {
    let mut seed = 0x5af432ceu32;
    for n in 0..50 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let scale = 1 + n % 3;
        let (b, r, _) = fixture(seed, scale, n % 2 == 0, 7 * n - 45, false);
        for rad in [None, Some(q(scale))] {
            let net = plan(&b, &r, rad)
                .unwrap()
                .prepare(4096)
                .unwrap()
                .extract()
                .unwrap();
            check(&net, false);
        }
    }
}

fn coeff(out: &Sample, id: usize) -> f64 {
    out.row.iter().find(|r| r.0 == id).map_or(0., |r| r.1[0])
}
// This path evaluates the actual interiors rather than the limiting branches.
// An independent one-sided cubic stencil detects a projected trace-only fix.
fn stencil(space: &Space, idx: usize, at: X, dir: X) {
    let face = sample(space, idx, at, dir, ZERO);
    let h = 1. / 4096.;
    let samples: Vec<_> = (1..=4)
        .map(|k| {
            sample(
                space,
                idx,
                from_fn(|j| at[j] + k as f64 * h * dir[j]),
                ZERO,
                ZERO,
            )
        })
        .collect();
    for (id, [v, d, dd]) in face.row {
        let y: Vec<_> = samples.iter().map(|s| coeff(s, id) - v).collect();
        let g = (48. * y[0] - 36. * y[1] + 16. * y[2] - 3. * y[3]) / (12. * h);
        let b = (-104. * y[0] + 114. * y[1] - 56. * y[2] + 11. * y[3]) / (12. * h * h);
        assert!((g - d).abs() < 2e-6 * (1. + d.abs()), "{g} {d}");
        assert!((b - dd).abs() < 2e-4 * (1. + dd.abs()), "{b} {dd}");
    }
}
#[test]
fn refusal_and_interior() {
    let (b, r, _) = fixture(21, 2, false, 12, false);
    let mut s = plan(&b, &r, None)
        .unwrap()
        .prepare(4096)
        .unwrap()
        .extract()
        .unwrap();
    let space = Space::new(&s).unwrap();
    let bad = Path {
        at: [0., 0.25, 0.5],
        first: ZERO,
        second: ZERO,
    };
    let i = s.elements.iter().position(|e| e.kind != Kind::Hex).unwrap();
    assert!(space.sample(i, bad).is_err());
    assert!(space.sample(s.elements.len(), bad).is_err());
    assert!(space
        .sample(
            0,
            Path {
                at: [f64::NAN; 3],
                ..bad
            }
        )
        .is_err());
    for f in &s.faces {
        for (i, &e) in f.pair.iter().enumerate() {
            let k = s.elements[e].kind;
            let p = at_face(k, f.axis, i == 0, [0.375, 0.625]);
            let dir = from_fn(|j| [0.625, 0.25, 0.5][j] - p[j]);
            if k != Kind::Hex || f.axis != 0 {
                stencil(&space, e, p, dir);
            }
        }
    }
    let id = s.faces[0].pair;
    s.faces[0].pair = [id[0], id[0]];
    assert!(Space::new(&s).is_err());
    s.faces[0].pair = id;
    s.controls[0][3] = q(0);
    assert!(Space::new(&s).is_err());
}
