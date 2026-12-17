//! Independent multinomial evaluation on both sides of the conversion.
use super::*;
use solidcraft_trivariate::section_patches::mixed_sweep::post::{prepare, Row, Spline, H};
use std::collections::{BTreeMap, BTreeSet};

fn power(v: &Q, n: usize) -> Q {
    (0..n).fold(q(1), |p, _| p * v)
}
fn fac(i: usize) -> i64 {
    [1, 1, 2, 6][i]
}
fn b(n: usize, i: usize, x: &Q) -> Q {
    q(fac(n) / fac(i) / fac(n - i)) * power(x, i) * power(&(q(1) - x), n - i)
}

fn direct(net: &[H], kind: Kind, x: &Q, y: &Q, z: &Q) -> H {
    let (p, r) = match (kind, net.len()) {
        (Kind::Hex, 16) => (1, 1),
        (Kind::Hex, 48) => (3, 2),
        (Kind::Hex, 64) => (3, 3),
        (Kind::Prism { .. }, 20) => (0, 1),
        (Kind::Prism { .. }, 40) => (0, 3),
        _ => panic!(),
    };
    let mut at = 0;
    let mut acc = std::array::from_fn(|_| q(0));
    for i in 0..=3 {
        for j in 0..=if p == 0 { i } else { p } {
            let a = if p == 0 {
                q(6 / fac(3 - i) / fac(i - j) / fac(j))
                    * power(&(q(1) - x), 3 - i)
                    * power(&(x - y), i - j)
                    * power(y, j)
            } else {
                b(3, i, x) * b(p, j, y)
            };
            for k in 0..=r {
                let w = &a * b(r, k, z);
                for (u, v) in acc.iter_mut().zip(&net[at]) {
                    *u += &w * v;
                }
                at += 1;
            }
        }
    }
    assert_eq!(at, net.len());
    acc
}

use solidcraft_trivariate::section_patches::mixed_sweep::{direct::plan, Cell};
fn point_check(cells: &[Cell], net: impl Fn(&Cell) -> Vec<[Q; 3]>, s: &Spline) {
    let mut covered = vec![q(0); cells.len()];
    for e in &s.elements {
        let c = &cells[e.parent];
        let original: Vec<_> = net(c)
            .into_iter()
            .zip(&c.weights)
            .map(|([x, y, z], w)| [x * w, y * w, z * w, w.clone()])
            .collect();
        let recovered = s.bernstein(e);
        let x = q(3) / q(5);
        let y = q(2) / q(7);
        let z = q(1) / q(3);
        let [v, w] = &e.window;
        let to_parent = |u: &Q, b: &[Q; 2]| &b[0] + u * (&b[1] - &b[0]);
        covered[e.parent] += (&v[1] - &v[0]) * (&w[1] - &w[0]);
        let old = direct(&original, c.kind, &x, &to_parent(&y, v), &to_parent(&z, w));
        let new = direct(&recovered, e.kind, &x, &y, &z);
        for k in 0..3 {
            assert_eq!(&old[k] * &new[3], &new[k] * &old[3]);
        }
    }
    assert!(covered.iter().all(Q::is_one));
}

// Constant, linear and quadratic jets of EVERY active scalar column.
// The check uses independent forward/backward differences in the two charts.
fn cancel(terms: &[(&Row, Q)]) {
    let mut sum = BTreeMap::new();
    for (r, coef) in terms {
        for (i, w) in r.iter() {
            *sum.entry(i).or_insert_with(Q::zero) += coef * w;
        }
    }
    assert!(sum.values().all(Q::is_zero));
}

fn check_columns(s: &Spline) {
    for e in &s.elements {
        let rows = &s.rows[e.first..e.first + e.len()];
        let n = rows
            .iter()
            .flatten()
            .map(|(i, _)| i)
            .collect::<BTreeSet<_>>()
            .len();
        assert_eq!(n, e.len());
    }
    for f in &s.faces {
        let [a, b] = f.pair.map(|i| &s.elements[i]);
        if a.kind != Kind::Hex || b.kind != Kind::Hex {
            assert_eq!(f.order, 0);
            continue;
        }
        let stride = [16, 4, 1][f.axis];
        for i in (0..64).filter(|i| i / stride % 4 == 0) {
            let j = a.first + i + 3 * stride;
            let k = b.first + i;
            let r = &s.rows;
            assert_eq!(r[j], r[k]);
            let t = &f.left;
            let u = q(1) - t;
            if f.order >= 1 {
                cancel(&[
                    (&r[j], u.clone()),
                    (&r[j - stride], -&u),
                    (&r[k + stride], -t),
                    (&r[k], t.clone()),
                ]);
            }
            if f.order == 2 {
                cancel(&[
                    (&r[j], &u * &u),
                    (&r[j - stride], -q(2) * &u * &u),
                    (&r[j - 2 * stride], &u * &u),
                    (&r[k + 2 * stride], -t * t),
                    (&r[k + stride], q(2) * t * t),
                    (&r[k], -t * t),
                ]);
            }
        }
    }
}

fn verify_post(a: &Atlas) -> ([usize; 3], [usize; 3]) {
    let initial = format!("{:?} {:?}", a.cells, a.joins);
    assert!(matches!(prepare(a, a.cells.len()), Err("post_cell_budget")));
    let s = prepare(a, 4096).unwrap().extract().unwrap();
    assert_eq!(initial, format!("{:?} {:?}", a.cells, a.joins));
    point_check(&a.cells, |c| a.net(c), &s);
    check_columns(&s);
    potential(&s);
    let mut existing = [0; 3];
    let mut n = [0; 3];
    for f in &s.faces {
        n[f.order] += 1;
        let [l, r] = f.pair.map(|i| s.elements[i].parent);
        if l != r {
            existing[f.order] += 1;
        }
    }
    (n, existing)
}

#[test]
fn post_replay() {
    let doc = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let r = request(doc.field("side").unwrap().clone(), -25, 40);
    for a in [construct(base, &r).unwrap(), round(base, &r, 2).unwrap()] {
        let n = verify_post(&a);
        eprintln!("replayed {:?}", n);
        assert!(n.1[2] > 0);
    }
}

#[test]
fn disturbed_weight() {
    let (base, r, _) = fixture(45, 2, true, -17, false);
    let mut a = round(&base, &r, 2).unwrap();
    let cell = a.cells.iter_mut().find(|c| c.weights.len() == 48).unwrap();
    cell.weights[0] += q(1);
    assert!(matches!(prepare(&a, 4096), Err("post_gauge")));
}

fn sweep(mut seed: u32, n: i64, holdout: bool) {
    let mut tally = [0; 3];
    let mut smooth = 0;
    let mut original = 0;
    let mut inherited = [0; 3];
    for i in 0..n {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let scale = 1 + i % 3;
        let shift = if holdout { 29 - 7 * i } else { i * 3 - 41 };
        let (base, req, _) = fixture(seed, scale, i % 2 == 0, shift, false);
        for a in [
            construct(&base, &req).unwrap(),
            round(&base, &req, scale).unwrap(),
        ] {
            let (counts, old) = verify_post(&a);
            if old[1] + old[2] > 0 {
                original += 1;
            }
            for k in 0..3 {
                tally[k] += counts[k];
                inherited[k] += old[k];
            }
            if counts[1] + counts[2] > 0 {
                smooth += 1;
            }
        }
    }
    eprintln!(
        "n={} smooth={} faces={tally:?} original={original} existing={inherited:?}",
        2 * n,
        smooth
    );
}

#[test]
#[ignore = "T3 offline conversion"]
fn post_generator() {
    sweep(0x9322_d107, 50, false);
}

#[test]
#[ignore = "frozen post-conversion holdout"]
fn post_holdout() {
    sweep(0xc451_c9ea, 10, true);
}

#[test]
fn post_cylinders() {
    for turn in [false, true] {
        let (base, r, _) = fixture(1, 2, turn, 31, true);
        let a = construct(&base, &r).unwrap();
        eprintln!("cylinders {:?}", verify_post(&a));
    }
}

// Relax all topological restrictions. Even the best choice of a single
// positive length ratio per face cannot repair a non-collinear tangent.
fn potential(s: &Spline) {
    let nets: Vec<_> = s.elements.iter().map(|e| s.bernstein(e)).collect();
    let mut tally = [[0; 6]; 3];
    for f in &s.faces {
        let [l, r] = f.pair;
        let counts = &mut tally[f.axis];
        if s.elements[l].kind != Kind::Hex || s.elements[r].kind != Kind::Hex {
            counts[0] += 1;
            continue;
        }
        let (a, b) = (&nets[l], &nets[r]);
        let d = [16, 4, 1][f.axis];
        let mut common = None;
        let mut kind = 4 + usize::from(f.order > 0);
        for i in (0..64).filter(|i| i / d % 4 == 0) {
            let mut local = None;
            for k in 0..4 {
                let u = &a[i + 3 * d][k] - &a[i + 2 * d][k];
                let v = &b[i + d][k] - &b[i][k];
                if u.is_zero() && v.is_zero() {
                    continue;
                }
                if &u * &v <= q(0) {
                    kind = 1;
                    break;
                }
                let scale = u / v;
                if local.as_ref().is_some_and(|t| *t != scale) {
                    kind = 2;
                    break;
                }
                if common.as_ref().is_some_and(|t| *t != scale) {
                    kind = 3;
                }
                local = Some(scale.clone());
                common = Some(scale);
            }
            if kind < 3 {
                break;
            }
        }
        counts[kind] += 1;
        if f.order > 0 {
            assert_eq!(kind, 5);
        }
    }
    eprintln!("face diagnostics [prism, sign, direction, varying, blocked, smooth] {tally:?}");
}

fn inspect(base: &Json, req: &TransverseProfileRequest, r: Option<Q>) -> ([usize; 3], f64) {
    let a = plan(base, req, r).unwrap();
    let before = format!("{:?} {:?}", a.cells, a.joins);
    let s = a.prepare(4096).unwrap().extract().unwrap();
    assert_eq!(before, format!("{:?} {:?}", a.cells, a.joins));
    point_check(&a.cells, |c| a.net(c), &s);
    check_columns(&s);
    let mut existing = [0; 3];
    for f in &s.faces {
        let [l, r] = f.pair.map(|i| s.elements[i].parent);
        if l != r {
            existing[f.order] += 1;
        }
    }
    let v = a.volume.to_f64().unwrap() + a.volume_pi.to_f64().unwrap() * std::f64::consts::PI;
    (existing, v)
}

#[test]
fn direct_replay() {
    let doc = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let req = request(doc.field("side").unwrap().clone(), -25, 40);
    let (a, v) = inspect(base, &req, None);
    let (b, w) = inspect(base, &req, Some(q(2)));
    eprintln!("direct plain={a:?} rounded={b:?} volume={v} and {w}");
    assert!((v - 167146.48387703078).abs() < 1.0);
    assert!((w - 166928.94103987925).abs() < 1.0);
    let old = round(base, &req, 2).unwrap();
    assert!(b[2] > verify_post(&old).1[2]);
    assert!(plan(base, &req, Some(q(5))).is_err());
    assert!(plan(base, &req, Some(q(0))).is_err());
}

#[test]
fn direct_cylinders() {
    let mut prior = None;
    for turn in [false, true] {
        let (base, req, _) = fixture(1, 2, turn, 31, true);
        let (faces, v) = inspect(&base, &req, None);
        eprintln!("direct cylinders {faces:?} volume={v}");
        if let Some(n) = prior {
            assert_eq!(n, faces);
        }
        prior = Some(faces);
        let expected = 80_f64.powi(3) - std::f64::consts::PI * 64. * 144. + 16. * 512. / 3.;
        assert!((v - expected).abs() < 2.);
        let old = construct(&base, &req).unwrap();
        assert!(faces[2] > verify_post(&old).1[2]);
    }
}

fn direct_pairs(mut seed: u32, n: i64, held: bool) {
    let pi = std::f64::consts::PI;
    let mut total = [0; 3];
    let mut smooth = 0;
    for i in 0..n {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let scale = 1 + i % 3;
        let shift = if held { 29 - 7 * i } else { i * 3 - 41 };
        let (base, req, exact) = fixture(seed, scale, i % 2 == 0, shift, false);
        let (plain, v) = inspect(&base, &req, None);
        let (rounded, w) = inspect(&base, &req, Some(q(scale)));
        let cube = (scale as f64).powi(3);
        assert!((v - exact.to_f64().unwrap()).abs() < 0.1 * cube);
        assert!((v - w - (160. * (1. - pi / 4.) - 4. * (5. / 3. - pi / 2.)) * cube).abs() < 1e-8);
        for f in [plain, rounded] {
            if f[1] + f[2] > 0 {
                smooth += 1;
            }
            for k in 0..3 {
                total[k] += f[k];
            }
        }
    }
    eprintln!("direct n={} smooth={smooth} existing={total:?}", 2 * n);
}

#[test]
#[ignore = "T3 direct sketch construction"]
fn direct_generator() {
    direct_pairs(0x9322_d107, 50, false);
}

#[test]
#[ignore = "reserved direct sketch construction"]
fn direct_holdout() {
    direct_pairs(0x7d714f82, 10, true);
}
