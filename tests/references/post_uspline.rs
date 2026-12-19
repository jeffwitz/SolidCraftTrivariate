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

#[path = "mixed_jets.rs"]
mod jets;

mod sectors {
    use super::*;
    use solidcraft_trivariate::{
        edge_ops::{EdgeOperation, RationalMeasure},
        section_patches::mixed_sweep::direct::extrude_corner,
    };

    fn mm(v: i128) -> RationalMeasure {
        RationalMeasure {
            numerator: v,
            denominator: 1,
        }
    }

    fn frame(turn: usize, shift: i64) -> PocketFrame {
        let mut f = PocketFrame {
            origin: [shift, -shift, 2 * shift].map(q),
            x_axis: [1, 0, 0].map(q),
            y_axis: [0, 1, 0].map(q),
            normal: [0, 0, 1].map(q),
        };
        for a in [&mut f.x_axis, &mut f.y_axis, &mut f.normal] {
            a.rotate_left(turn);
        }
        f
    }

    fn check(seed: u32, scale: i64, turn: usize, round: bool) {
        let w = scale * (12 + i64::from(seed % 17));
        let h = scale * (15 + i64::from((seed >> 8) % 9));
        let d = q(scale * (1 + i64::from((seed >> 12) % 31)));
        let v = scale * (1 + i64::from((seed >> 5) % 4));
        let u = if round { v } else { v + scale };
        let mut p = match seed % 3 {
            0 => vec![[w, h], [0, h], [w, 0]],
            1 => vec![[w, h], [0, h], [0, 0], [w, 0]],
            _ => vec![[w, h], [0, h], [0, h / 2], [w / 2, 0], [w, 0]],
        }
        .into_iter()
        .map(|a| a.map(q))
        .collect::<Vec<_>>();
        let i = seed as usize % p.len();
        p.rotate_right(i);
        let f = frame(turn, i64::from(seed % 101) - 50);
        let op = if round {
            EdgeOperation::Fillet {
                radius_mm: mm(v.into()),
            }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: mm(v.into()),
                setback_second_mm: mm(u.into()),
            }
        };
        let s = extrude_corner(&p, i, &f, &d, op, p.len() + 1).unwrap();
        jets::check(&s, false);
        assert_eq!(s.elements.len(), p.len() + 1);
        assert!(s.faces.iter().all(|face| face.order == 0));
        check_columns(&s);
        let nets = s
            .elements
            .iter()
            .map(|e| s.bernstein(e))
            .collect::<Vec<_>>();
        for k in 0..nets.len() {
            let next = (k + 1) % nets.len();
            for a in 0..4 {
                let offset = 2 * a * (a + 1);
                for z in 0..4 {
                    let (l, r) = (offset + 4 * a + z, offset + z);
                    assert_eq!(nets[k][l], nets[next][r]);
                    assert_eq!(
                        s.rows[s.elements[k].first + l],
                        s.rows[s.elements[next].first + r]
                    );
                }
            }
        }
        let local = |v: &H, dir: &[Q; 3]| -> Q {
            (0..3)
                .map(|k| (&v[k] / &v[3] - &f.origin[k]) * &dir[k])
                .sum()
        };
        for k in 0..=4 {
            let t = q(k) / q(4);
            let m = direct(&nets[0], s.elements[0].kind, &q(1), &t, &t);
            let x = (local(&m, &f.x_axis) - q(w - u)) / q(u);
            let y = (local(&m, &f.y_axis) - q(h - v)) / q(v);
            assert!(x >= q(0) && y >= q(0));
            assert_eq!(local(&m, &f.normal), &d * &t);
            if round {
                assert_eq!(&x * &x + &y * &y, q(1));
            } else {
                assert_eq!(&x + &y, q(1));
            }
            if k == 0 {
                assert_eq!(x, q(1));
            }
            if k == 4 {
                assert_eq!(y, q(1));
            }
        }
    }

    #[test]
    fn exact_corner_and_crease() {
        for seed in [21, 22, 23] {
            for turn in 0..3 {
                for round in [true, false] {
                    check(seed, 1 + turn as i64, turn, round);
                }
            }
        }
    }
    #[test]
    #[ignore = "T3 triangular sector generation"]
    fn sector_generator() {
        let mut seed = 0x323dfe12u32;
        for i in 0..50 {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            for r in [true, false] {
                check(seed, 1 + (i % 5) as i64, i % 3, r);
            }
        }
    }
    #[test]
    fn refuse_bad_sector() {
        let p = [[4, 4], [0, 4], [0, 0], [4, 0]].map(|a| a.map(q));
        let f = frame(0, 0);
        let op = |r| EdgeOperation::Fillet { radius_mm: mm(r) };
        for (r, depth, cap) in [(0, 2, 5), (4, 2, 5), (1, 0, 5), (1, 2, 4)] {
            assert!(extrude_corner(&p, 0, &f, &q(depth), op(r), cap).is_err());
        }
        let mut bad = p.clone();
        bad[0][0] = q(3);
        assert!(extrude_corner(&bad, 0, &f, &q(2), op(1), 5).is_err());
        let mut rev = p.clone();
        rev.reverse();
        assert!(extrude_corner(&rev, 0, &f, &q(2), op(1), 5).is_err());
        let mut bad = f.clone();
        bad.normal[2] = q(-1);
        assert!(extrude_corner(&p, 0, &bad, &q(2), op(1), 5).is_err());
        assert_eq!(p[0], [q(4), q(4)]);
    }
}

#[path = "compatible_lines.rs"]
mod lines;

fn transform_profiles(data: &mut Json, world: bool) {
    match data {
        Json::Array(values) => values.iter_mut().for_each(|v| transform_profiles(v, world)),
        Json::Object(fields) => {
            for (key, value) in fields {
                match key.as_str() {
                    "controls" => {
                        let Json::Array(points) = value else { panic!() };
                        for point in points {
                            let Json::Array(p) = point else { panic!() };
                            let [x, y, w] = [0, 1, 2].map(|i| p[i].number::<i64>().unwrap());
                            let [a, b] = if world {
                                [11 * w - 2 * y, 2 * x - 9 * w]
                            } else {
                                [2 * x, 2 * y]
                            };
                            p[0] = Json::Number(a.to_string());
                            p[1] = Json::Number(b.to_string());
                        }
                    }
                    "height_mm" => *value = Json::Number("100".into()),
                    "z_interval_mm" => *value = parse("[0,100]").unwrap(),
                    _ => transform_profiles(value, world),
                }
            }
        }
        _ => {}
    }
}

#[test]
fn wall_junction_mixed_prism_replay() {
    use solidcraft_trivariate::section_patches::mixed_sweep::post::wall_junction::Labels;
    let doc = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    for moved in [false, true] {
        let mut base = doc.field("base").unwrap().clone();
        let mut side = doc.field("side").unwrap().clone();
        let scale = if moved { 2 } else { 1 };
        if moved {
            transform_profiles(&mut base, true);
            transform_profiles(&mut side, false);
        }
        let mut r = request(side, -25 * scale, 40 * scale);
        if moved {
            r.frame.origin = [61, -9, 0].map(q);
            r.frame.x_axis = [0, 1, 0].map(q);
            r.frame.normal = [1, 0, 0].map(q);
        }
        for a in [
            construct(&base, &r).unwrap(),
            round(&base, &r, 2 * scale).unwrap(),
        ] {
            let mesh = prepare(&a, 4096).unwrap();
            // Stress the incidence machinery with distinct synthetic side groups;
            // the archive does not carry authored IDs on working exterior sides.
            let mut labels: Labels = mesh
                .exterior_sides()
                .unwrap()
                .keys()
                .map(|&k| (k, Some(k.1)))
                .collect();
            let key = *labels.keys().next().unwrap();
            let value = labels.remove(&key).unwrap();
            assert!(matches!(
                mesh.extract_wall_first(&labels),
                Err("wall_incomplete_labels")
            ));
            labels.insert(key, value);
            let (p, s) = mesh.extract_wall_first(&labels).unwrap();
            assert!(s.elements.iter().any(|e| e.kind != Kind::Hex));
            assert!(!p.rails.is_empty());
            assert!(!p.zones.is_empty());
            check_columns(&s);
            point_check(&a.cells, |c| a.net(c), &s);
            let plain = mesh.clone().extract().unwrap();
            labels.values_mut().for_each(|v| *v = None);
            let (empty, fallback) = mesh.extract_wall_first(&labels).unwrap();
            assert!(empty.rails.is_empty() && empty.zones.is_empty());
            assert_eq!(plain.rows, fallback.rows);
            assert_eq!(plain.controls, fallback.controls);
        }
    }
}

#[path = "corner_prisms.rs"]
mod mixed_sectors;
