//! Audits on regenerated plans. Match incidence before comparing orders.
use super::*;
use solidcraft_trivariate::section_patches::mixed_sweep::coupled;

fn same_topology(a: &Plan, b: &Plan) {
    assert_eq!(a.volume_pi, b.volume_pi);
    assert_eq!(a.joins.len(), b.joins.len());
    for (x, y) in a.joins.iter().zip(&b.joins) {
        assert_eq!(
            (x.cells, x.axis, x.partial, &x.window),
            (y.cells, y.axis, y.partial, &y.window)
        );
    }
    assert_eq!(a.cells.len(), b.cells.len());
    for (x, y) in a.cells.iter().zip(&b.cells) {
        assert_eq!(
            (x.kind, &x.sources, &x.weights),
            (y.kind, &y.sources, &y.weights)
        );
        let (p, r) = (a.net(x), b.net(y));
        for (u, v) in p.iter().zip(&r) {
            let t = |w: &[Q; 3]| {
                (0..3)
                    .map(|d| &w[d] * &a.sweep_frame().x_axis[d])
                    .sum::<Q>()
            };
            assert_eq!(t(u), t(v));
        }
    }
}

fn compare_plans(a: &Plan, b: &Plan, verbose: bool) -> [[usize; 3]; 2] {
    same_topology(a, b);
    let g = a.global(4096).unwrap();
    let n = b.global(4096).unwrap();
    let s = &n.spline;
    assert!(s.controls.iter().all(|h| h[3] > q(0)));
    check_columns(s);
    let sizes = supports(s);
    let counts = [g.counts(), n.counts()];
    if verbose {
        let o = b.prepare(4096).unwrap().extract().unwrap();
        point_check(&b.cells, |c| b.net(c), &o);
        partition(&o, &n, b.sweep_frame());
        let mut axis = [[0; 3]; 3];
        let mut transitions = axis;
        assert_eq!(o.faces.len(), g.original_orders.len());
        for ((f, &before), &after) in o
            .faces
            .iter()
            .zip(&g.original_orders)
            .zip(&n.original_orders)
        {
            let [l, r] = f.pair.map(|i| o.elements[i].parent);
            if l != r {
                transitions[before][after] += 1;
                axis[f.axis][after] += 1;
            }
        }
        let faults = audit(s);
        eprintln!("orders {counts:?} axis={axis:?} transitions={transitions:?} audit {:?} -> {faults:?} elements {} -> {} controls {} -> {} support={sizes:?} volume difference {:.12}",audit(&g.spline),g.spline.elements.len(),s.elements.len(),g.spline.controls.len(),s.controls.len(),(&b.volume-&a.volume).to_f64().unwrap());
        if !b.volume_pi.is_zero() {
            assert_eq!(counts[0], [170, 304, 508]);
            assert!(counts[1][0] < 170 && counts[1][2] >= 508 && faults[0] < 110);
            assert!(s.controls.len() <= 6231 && sizes.1 <= 64);
        }
    }
    assert!(
        counts[1][0] <= counts[0][0] && counts[1][2] >= counts[0][2],
        "{counts:?}"
    );
    counts
}

#[test]
fn rounded_and_plain() {
    let doc = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let req = request(doc.field("side").unwrap().clone(), -25, 40);
    for (r, expected) in [(Some(q(2)), 166928.94103987925), (None, 167146.48387703078)] {
        let a = plan(base, &req, r.clone()).unwrap();
        let b = coupled::plan(base, &req, r).unwrap();
        let v = b.volume.to_f64().unwrap() + std::f64::consts::PI * b.volume_pi.to_f64().unwrap();
        eprintln!("new volume {v}");
        compare_plans(&a, &b, true);
        assert!((v - expected).abs() < 1.0);
    }
}

fn circles(seed: u32, scale: i64, turn: bool, shift: i64, round: bool) -> [[usize; 3]; 2] {
    let (base, req, _) = fixture(seed, scale, turn, shift, true);
    let radius = round.then(|| q(scale));
    let a = plan(&base, &req, radius.clone()).unwrap();
    let b = coupled::plan(&base, &req, radius).unwrap();
    let pi = std::f64::consts::PI;
    let r = f64::from(3 + seed % 6);
    let loss = if round {
        160. * (1. - pi / 4.) - 4. * (5. / 3. - pi / 2.)
    } else {
        0.
    };
    let exact = 40_f64.powi(3) - pi * r * r * (40. + 32.) + 16. * r.powi(3) / 3. - loss;
    let v = b.volume.to_f64().unwrap() + pi * b.volume_pi.to_f64().unwrap();
    assert!((v / (scale as f64).powi(3) - exact).abs() < 2.);
    compare_plans(&a, &b, false)
}

#[test]
fn controls() {
    for turn in [false, true] {
        let n = circles(1, 2, turn, 31, false);
        eprintln!("circle turn={turn} {n:?}");
        let (base, req, exact) = fixture(45, 2, turn, -17, false);
        let a = plan(&base, &req, None).unwrap();
        let b = coupled::plan(&base, &req, None).unwrap();
        assert_eq!(b.volume, exact);
        same_topology(&a, &b);
        for (x, y) in a.cells.iter().zip(&b.cells) {
            assert_eq!(a.net(x), b.net(y));
        }
        let before = base.to_string();
        for r in [q(0), -q(1), q(41)] {
            assert!(coupled::plan(&base, &req, Some(r)).is_err());
        }
        let mut bad = req.clone();
        bad.depth = q(1);
        assert!(coupled::plan(&base, &bad, None).is_err());
        assert_eq!(before, base.to_string());
    }
}

fn batch(mut seed: u32, n: i64, held: bool) {
    let mut total = [[0; 3]; 2];
    let mut inputs = vec![];
    for i in 0..n {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let shift = if held { 29 - 7 * i } else { 3 * i - 41 };
        inputs.push((seed, 1 + i % 3, i % 2 == 0, shift, i % 2 == 1));
    }
    for group in inputs.chunks(4) {
        std::thread::scope(|scope| {
            let jobs: Vec<_> = group
                .iter()
                .map(|&(s, k, t, d, r)| scope.spawn(move || circles(s, k, t, d, r)))
                .collect();
            for job in jobs {
                let counts = job.join().unwrap();
                for j in 0..2 {
                    for k in 0..3 {
                        total[j][k] += counts[j][k];
                    }
                }
            }
        });
    }
    eprintln!("paired {n} held={held} {total:?}");
}
#[test]
#[ignore = "T3 paired sketch fits"]
fn development() {
    batch(0x9322d107, 50, false);
}
#[test]
#[ignore = "reserved sketch fits"]
fn reserved() {
    batch(0x3c9b8e17, 10, true);
}
