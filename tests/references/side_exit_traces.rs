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
// more distinct rationals than that bound. The sweep is piecewise linear
// in t, so check both endpoints of every segment including interior knots.
fn wall(part: &Sketch, p: Placement, i: usize, parent: &NurbsVolume, clock: &Json) -> [Q; 2] {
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
    for j in 0..l {
        let knot = parent.knots[2][j + 1];
        let t = Q::new(knot.numerator().into(), knot.denominator().into());
        let face: Vec<_> = (0..m).map(|k| parent.controls[k * l + j].map(q)).collect();
        for k in 0..=count {
            let u = q(k) / q(count);
            let v = &a + (&b - &a) * &r * &u / (q(1) - &u + &r * &u);
            let [x, y, w] = evaluate(&net, &v);
            let local = [(q(1) - &t) * &x, y, &t * &x * &part.slope];
            let c = evaluate(&face, &u);
            for k in 0..3 {
                let offset = (0..3).map(|d| &local[d] * q(p.axes[d][k])).sum::<Q>() * q(p.scale)
                    / q(p.divisor);
                assert_eq!(&w * &c[k], (&w * q(p.o[k]) + offset) * &c[3]);
            }
        }
    }
    if a < b {
        [a, b]
    } else {
        [b, a]
    }
}

pub fn verify_traces(part: &Sketch, p: Placement, b: &NurbsBody) {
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
            tracks[i].push(wall(part, p, i, parent, clock));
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
