//! Check the two openings and all the longitudinal ruling lines against
//! the design sketch, not a reconstruction from opposite ends of a cell.
use super::source::*;
use solidcraft_trivariate::{
    exact::bezier::{evaluate, Q},
    json::Json,
    nurbs_body::NurbsBody,
    nurbs_volume::NurbsVolume,
};

fn assert_plane(volume: &NurbsVolume, axis: usize, high: bool, p: Placement, owner: &str) {
    let fields = owner.split('_').collect::<Vec<_>>();
    let k = fields[1].parse::<usize>().unwrap();
    let dist = if fields[2] == "min" {
        0
    } else {
        assert_eq!(fields[2], "max");
        60 * p.scale
    };
    let row = volume.shape[axis + 1..].iter().product::<usize>();
    for (i, c) in volume.controls.iter().enumerate() {
        if (i / row) % volume.shape[axis] != usize::from(high) * (volume.shape[axis] - 1) {
            continue;
        }
        let t = (0..3)
            .map(|j| (q(c[j]) - q(c[3]) * q(p.o[j])) * q(p.axes[k][j]))
            .sum::<Q>();
        assert_eq!(t, q(c[3]) * q(dist) * q(p.divisor));
    }
}

// With the advertised fractional-linear source clock the cross-multiplied
// difference is polynomial of degree at most d_parent+d_sketch. Check at
// more distinct rationals than that bound. For approximations the pointwise
// error check is only diagnostic. The sweep is piecewise linear
// in t, so check both endpoints of every segment including interior knots.
fn wall(
    part: &Sketch,
    p: Placement,
    i: usize,
    parent: &NurbsVolume,
    clock: &Json,
    bound: &Q,
) -> [Q; 2] {
    let [a, b]: [Q; 2] = clock
        .field("endpoints")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|x| x.text().unwrap().parse().unwrap())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let r: Q = clock
        .field("ratio")
        .unwrap()
        .text()
        .unwrap()
        .parse()
        .unwrap();
    assert!(r > q(0));
    let src = &part.arcs[i];
    let net: Vec<_> = src.controls.iter().map(|c| c.map(q)).collect();
    let n = parent.degrees[1];
    let count = (n + src.degree) as i64;
    let [_, m, l] = parent.shape;
    assert_eq!(parent.degrees[2], 1);
    assert_eq!(m, n + 1);
    // Undo placement on every saved wall coefficient. The wall is ruled
    // along the design direction; on each parent a single plane is hit first.
    let local = |c: &[i64; 4]| -> [Q; 3] {
        std::array::from_fn(|k| {
            (0..3)
                .map(|j| (q(c[j]) / q(c[3]) - q(p.o[j])) * q(p.axes[k][j]))
                .sum::<Q>()
                / q(p.divisor * p.scale)
        })
    };
    let mut exits = std::collections::BTreeSet::new();
    for k in 0..m {
        let c = &parent.controls[k * l..(k + 1) * l];
        let [x, y, z] = local(&c[0]);
        assert_eq!(z, q(0));
        let dz = (&part.slope * &x).min(q(60));
        if &part.slope * &x != q(60) {
            exits.insert(dz == q(60));
        }
        for (j, h) in c.iter().enumerate() {
            assert_eq!(h[3], c[0][3]);
            let knot = parent.knots[2][j + 1];
            let z = Q::new(knot.numerator().into(), knot.denominator().into()) * &dz;
            assert_eq!(local(h), [&x - &z / &part.slope, y.clone(), z]);
        }
    }
    assert_eq!(exits.len(), 1);
    let face: Vec<_> = (0..m).map(|k| parent.controls[k * l].map(q)).collect();
    for k in 0..=count {
        let u = q(k) / q(count);
        let v = &a + (&b - &a) * &r * &u / (q(1) - &u + &r * &u);
        let [x, y, w] = evaluate(&net, &v);
        let c = evaluate(&face, &u);
        let at = |axis: usize| {
            (0..3)
                .map(|j| (&c[j] / &c[3] - q(p.o[j])) * q(p.axes[axis][j]))
                .sum::<Q>()
                / q(p.divisor)
        };
        assert_eq!(at(1), y * q(p.scale) / &w);
        let dx = at(0) - x * q(p.scale) / w;
        assert!(&dx * &dx <= bound * bound);
    }
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}

pub fn verify_traces(part: &Sketch, p: Placement, b: &NurbsBody) {
    verify_bound(part, p, b, &q(0));
}

pub fn verify_bound(part: &Sketch, p: Placement, b: &NurbsBody, bound: &Q) {
    let mut tracks = vec![vec![]; part.arcs.len()];
    let mut stock = std::collections::BTreeSet::new();
    for f in &b.boundary_regions {
        let role = |key| f.lineage.field(key).unwrap().text().unwrap();
        let id = role("sketch_entity_id");
        let parent = b
            .parents
            .iter()
            .find(|x| x.id == f.region.parent_id)
            .unwrap();
        if role("role") == "stock_face" {
            assert_eq!(role("operation_id"), "blank");
            stock.insert(id);
            assert_plane(parent, f.region.axis, f.region.upper, p, id);
        } else {
            assert_eq!(role("operation_id"), "passage");
            assert_eq!(role("role"), "through_wall");
            assert_eq!((f.region.axis, f.region.upper), (0, false));
            let i = id.strip_prefix("curve-").unwrap().parse::<usize>().unwrap();
            let clock = f.metadata.field("sketch_clock").unwrap();
            if *bound > q(0) {
                let m = f.metadata.field("wall_approximation").unwrap();
                assert_eq!(
                    m.field("bound_mm").unwrap().text().unwrap(),
                    bound.to_string()
                );
                for key in ["method", "domain"] {
                    assert!(!m.field(key).unwrap().text().unwrap().is_empty());
                }
            } else {
                assert!(f.metadata.field("wall_approximation").is_err());
            }
            tracks[i].push(wall(part, p, i, parent, clock, bound));
        }
    }
    assert_eq!(stock.len(), 6);
    for mut track in tracks {
        track.sort();
        let mut start = q(0);
        for [a, b] in track {
            assert_eq!(start, a);
            assert!(a < b);
            start = b;
        }
        assert_eq!(start, q(1));
    }
}

#[allow(dead_code)]
/// The saved wall must actually end on the derived stock planes.
/// Count each transition twice, once from each incident patch, at *exactly*
/// the same point. Work from the imported net, not the constructor's labels.
pub fn check_edge(
    b: &NurbsBody,
    p: Placement,
    exit: solidcraft_trivariate::section_patches::side_exit::Exit,
) {
    use solidcraft_trivariate::section_patches::side_exit::Exit;
    use std::collections::{BTreeMap, BTreeSet};
    let mut contacts = BTreeMap::<Q, Vec<bool>>::new();
    let mut seen = BTreeSet::new();
    for f in &b.boundary_regions {
        if f.feature != "feature/passage/wall" {
            continue;
        }
        let v = b
            .parents
            .iter()
            .find(|x| x.id == f.region.parent_id)
            .unwrap();
        let [_, n, m] = v.shape;
        let local = |i: usize| -> [Q; 3] {
            let c = v.controls[i * m + m - 1];
            std::array::from_fn(|k| {
                (0..3)
                    .map(|d| (q(c[d]) / q(c[3]) - q(p.o[d])) * q(p.axes[k][d]))
                    .sum::<Q>()
                    / q(p.divisor * p.scale)
            })
        };
        let on_floor = (0..n).all(|i| local(i)[2] == q(60));
        assert_ne!(on_floor, (0..n).all(|i| local(i)[0] == q(0)));
        seen.insert(on_floor);
        for i in [0, n - 1] {
            let [x, y, z] = local(i);
            if x == q(0) && z == q(60) {
                contacts.entry(y).or_default().push(on_floor);
            }
        }
    }
    assert_eq!(seen.contains(&true), exit != Exit::Side);
    assert_eq!(seen.contains(&false), exit != Exit::Opposite);
    assert_eq!(contacts.len(), if exit == Exit::AcrossEdge { 2 } else { 0 });
    for v in contacts.values_mut() {
        v.sort();
        assert_eq!(*v, [false, true]);
    }
}
