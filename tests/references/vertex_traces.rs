//! Read the saved first-hit traces in the sketch frame. Use exact incidence
//! and parallelism on coefficients, not the sector planes from the planner.
use super::source::*;
use solidcraft_trivariate::{
    exact::bezier::{evaluate, Q},
    json::Json,
    nurbs_body::NurbsBody,
    nurbs_volume::NurbsVolume,
};
use std::collections::{BTreeMap, BTreeSet};
type Point = [Q; 3];
fn local(h: &[i64; 4], p: Placement) -> Point {
    std::array::from_fn(|k| {
        (0..3)
            .map(|j| (q(h[j]) / q(h[3]) - q(p.o[j])) * q(p.axes[k][j]))
            .sum::<Q>()
            / q(p.divisor * p.scale)
    })
}
fn wall(
    c: &NurbsVolume,
    p: Placement,
    size: [i64; 3],
    v: [i64; 3],
    hits: &mut BTreeSet<usize>,
    joins: &mut BTreeMap<Point, Vec<usize>>,
) {
    let [_, n, l] = c.shape;
    let mut common = BTreeSet::from([0, 1, 2]);
    let mut ends = vec![];
    for k in 0..n {
        let r = &c.controls[k * l..(k + 1) * l];
        let a = local(&r[0], p);
        let b = local(&r[l - 1], p);
        assert_eq!(a[2], q(0));
        assert!(b[2] > q(0));
        let mut stop = vec![];
        for i in 0..3 {
            assert!(q(0) <= b[i] && b[i] <= q(size[i]));
            if b[i] == q(if v[i] > 0 { size[i] } else { 0 }) {
                stop.push(i)
            }
        }
        assert!(!stop.is_empty() && stop.len() <= 2);
        common.retain(|i| stop.contains(i));
        if (k == 0 || k + 1 == n) && stop.len() == 2 {
            ends.push(b.clone());
        }
        for (j, h) in r.iter().enumerate() {
            assert_eq!(h[3], r[0][3]);
            let t = c.knots[2][j + 1];
            let d = &b[2] * Q::new(t.numerator().into(), t.denominator().into()) / q(v[2]);
            assert_eq!(local(h, p), std::array::from_fn(|i| &a[i] + q(v[i]) * &d));
        }
    }
    assert_eq!(common.len(), 1);
    let axis = *common.first().unwrap();
    hits.insert(axis);
    for end in ends {
        joins.entry(end).or_default().push(axis);
    }
}
// Check the source clock and entry curve. Exact identities are tested at
// more points than the cross-product degree. For proxies this is diagnostic.
fn entry(
    c: &NurbsVolume,
    p: Placement,
    src: &solidcraft_trivariate::nurbs_cross::NurbsCurve2,
    metadata: &Json,
    bound: &Q,
) -> [Q; 2] {
    let clock = metadata.field("sketch_clock").unwrap();
    let number = |x: &Json| x.text().unwrap().parse::<Q>().unwrap();
    let [a, b]: [Q; 2] = clock
        .field("endpoints")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(number)
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let r = number(clock.field("ratio").unwrap());
    assert!(r > q(0));
    let net: Vec<_> = src.controls.iter().map(|h| h.map(q)).collect();
    let [_, n, l] = c.shape;
    let actual: Vec<_> = (0..n).map(|k| c.controls[k * l].map(q)).collect();
    let count = (src.degree + c.degrees[1]) as i64;
    for j in 0..=count {
        let u = q(j) / q(count);
        let v = &a + (&b - &a) * &r * &u / (q(1) - &u + &r * &u);
        let source = evaluate(&net, &v);
        let f = evaluate(&actual, &u);
        let err = (0..2)
            .map(|i| {
                let x = (0..3)
                    .map(|k| (&f[k] / &f[3] - q(p.o[k])) * q(p.axes[i][k]))
                    .sum::<Q>()
                    / q(p.divisor);
                (x - &source[i] * q(p.scale) / &source[2]).pow(2)
            })
            .sum::<Q>();
        assert!(err <= bound.pow(2));
    }
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}
pub fn verify(
    part: &Sketch,
    p: Placement,
    size: [i64; 3],
    v: [i64; 3],
    body: &NurbsBody,
    bound: &Q,
    expected: &[usize],
) {
    let mut joins = BTreeMap::new();
    let mut hits = BTreeSet::new();
    let mut seen = BTreeSet::new();
    let mut tracks = vec![vec![]; part.arcs.len()];
    for f in &body.boundary_regions {
        let c = body
            .parents
            .iter()
            .find(|c| c.id == f.region.parent_id)
            .unwrap();
        let lineage = |k| f.lineage.field(k).unwrap().text().unwrap();
        let id = lineage("sketch_entity_id");
        if lineage("role") == "stock_face" {
            assert_eq!(lineage("operation_id"), "blank");
            seen.insert(id);
            let fields = id.split('_').collect::<Vec<_>>();
            let k = fields[1].parse::<usize>().unwrap();
            let target = q(if fields[2] == "min" { 0 } else { size[k] });
            let i = f.region.axis;
            let stride = c.shape[i + 1..].iter().product::<usize>();
            for (j, h) in c.controls.iter().enumerate() {
                if (j / stride) % c.shape[i] == usize::from(f.region.upper) * (c.shape[i] - 1) {
                    assert_eq!(local(h, p)[k], target);
                }
            }
        } else {
            assert_eq!(lineage("role"), "through_wall");
            assert_eq!(lineage("operation_id"), "passage");
            assert_eq!((f.region.axis, f.region.upper), (0, false));
            let i = id.strip_prefix("curve-").unwrap().parse::<usize>().unwrap();
            let a = f.metadata.field("wall_approximation");
            if *bound > q(0) {
                let a = a.unwrap();
                assert_eq!(
                    a.field("bound_mm").unwrap().text().unwrap(),
                    bound.to_string()
                );
            } else {
                assert!(a.is_err());
            }
            tracks[i].push(entry(c, p, &part.arcs[i], &f.metadata, bound));
            wall(c, p, size, v, &mut hits, &mut joins);
        }
    }
    assert_eq!(seen.len(), 6);
    assert_eq!(hits, expected.iter().copied().collect());
    assert_eq!(
        joins.len(),
        match hits.len() {
            1 => 0,
            2 => 2,
            3 => 3,
            _ => unreachable!(),
        }
    );
    let mut pairs = BTreeSet::new();
    for a in joins.values_mut() {
        a.sort();
        assert_eq!(a.len(), 2);
        assert_ne!(a[0], a[1]);
        pairs.insert((a[0], a[1]));
    }
    assert_eq!(pairs.len(), hits.len() * (hits.len() - 1) / 2);
    for mut t in tracks {
        t.sort();
        let mut end = q(0);
        for [a, b] in t {
            assert_eq!(end, a);
            assert!(a < b);
            end = b;
        }
        assert_eq!(end, q(1));
    }
}
