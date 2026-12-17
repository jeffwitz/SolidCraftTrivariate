use super::*;
use solidcraft_trivariate::section_patches::mixed_sweep::{
    direct::{plan, Plan},
    strips::LocalStrips,
};

// Independent de Boor evaluation inside one original span. No knot removal
// or power conversion from the implementation under test.
fn evaluate(
    s: &solidcraft_trivariate::section_patches::mixed_sweep::strips::Strip,
    u: &Q,
) -> [Q; 12] {
    let p = s.degree();
    let knots = s.knots();
    let i = knots.partition_point(|v| v <= u) - 1;
    let mut d = s.controls()[i - p..=i].to_vec();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let k = i - p + j;
            let t = (u - &knots[k]) / (&knots[k + p + 1 - r] - &knots[k]);
            d[j] = std::array::from_fn(|m| (q(1) - &t) * &d[j - 1][m] + &t * &d[j][m]);
        }
    }
    d.pop().unwrap()
}

fn check(plan: &Plan, old: Option<&LocalStrips>) -> LocalStrips {
    let n = plan.cells.len();
    assert_eq!(
        plan.local_strips(n - 1, None).unwrap_err(),
        "mixed_strip_budget"
    );
    let view = plan.local_strips(n, old).unwrap();
    let cold = plan.local_strips(n, None).unwrap();
    assert_eq!(view.runs, cold.runs);
    assert_eq!(view.retained, cold.retained);
    assert_eq!(
        plan.local_strips(n, Some(&view)).unwrap().reused,
        view.runs.len()
    );
    let net = view.restore(plan).unwrap();
    for (i, c) in plan.cells.iter().enumerate() {
        assert_eq!(net[i], plan.net(c));
    }
    let frame = plan.sweep_frame();
    for r in &view.runs {
        let s = &r.spline;
        assert_eq!(s.controls().len() + s.degree() + 1, s.knots().len());
        for (j, &i) in r.cells.iter().enumerate() {
            let u = (&s.breaks()[j] * q(2) + &s.breaks()[j + 1]) / q(3);
            let value = evaluate(s, &u);
            for k in 0..4 {
                for axis in 0..3 {
                    let coord = &frame.origin[axis]
                        + &frame.x_axis[axis] * &value[3 * k]
                        + &frame.y_axis[axis] * &value[3 * k + 1]
                        + &frame.normal[axis] * &value[3 * k + 2];
                    let cubic = [8, 12, 6, 1]
                        .iter()
                        .enumerate()
                        .map(|(h, &w)| q(w) * &net[i][4 * h + k][axis])
                        .sum::<Q>()
                        / q(27);
                    assert_eq!(coord, cubic);
                }
            }
        }
    }
    view
}

fn pairs(mut seed: u32, count: usize) {
    for i in 0..count {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let scale = 1 + i as i64 % 4;
        let (base, req, exact) = fixture(seed, scale, i % 2 == 0, i as i64 * 5 - 120, false);
        let p = plan(&base, &req, None).unwrap();
        assert_eq!(p.volume, exact);
        let old = check(&p, None);
        let changed = plan(&base, &req, Some(q(scale))).unwrap();
        let new = check(&changed, Some(&old));
        assert_ne!(old.retained.len(), new.retained.len());
    }
}

#[test]
fn transformed_pairs() {
    pairs(0xa53c_b471, 50);
}
#[test]
#[ignore = "reserved sample"]
fn reserved() {
    pairs(0xbd81_731a, 10);
}

#[test]
fn curved_and_invalid() {
    for (s, r, t) in [(1, false, 0), (2, true, -11), (3, false, 7)] {
        let (b, c, _) = fixture(235, s, r, t, true);
        let mut p = plan(&b, &c, None).unwrap();
        let v = check(&p, None);
        p.cells[0].weights[0] = q(0);
        assert_eq!(
            p.local_strips(p.cells.len(), Some(&v)).unwrap_err(),
            "mixed_strip_weight"
        );
    }
}

#[test]
fn named() {
    let doc = parse(include_str!("../regressions/perforated_clearance.json")).unwrap();
    let base = doc.field("base").unwrap();
    let r = request(doc.field("side").unwrap().clone(), -25, 40);
    let mut old = None;
    for round in [None, Some(q(2))] {
        let p = plan(base, &r, round).unwrap();
        let v = check(&p, old.as_ref());
        let mut degrees = [0; 4];
        let mut mult = [0; 4];
        for run in &v.runs {
            let s = &run.spline;
            degrees[s.degree()] += run.cells.len();
            for u in &s.breaks()[1..s.breaks().len() - 1] {
                mult[s.knots().iter().filter(|x| *x == u).count()] += 1;
            }
        }
        let before: usize = p.cells.iter().map(|c| c.weights.len()).sum();
        let after = v
            .retained
            .iter()
            .map(|&i| p.cells[i].weights.len())
            .sum::<usize>()
            + v.runs
                .iter()
                .map(|r| 4 * r.spline.controls().len())
                .sum::<usize>();
        let compat = p.compatible(4096).unwrap();
        println!("source {} degrees {:?} retained {} strips {} mult {:?} before {} after {} compatible {} reused {}",p.cells.len(),degrees,v.retained.len(),v.runs.len(),mult,before,after,compat.controls.len(),v.reused);
        old = Some(v);
    }
}
