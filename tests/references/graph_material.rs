//! Verify the entire deformed stock against the unit-voxel oracle on the
//! reference boxes. Compare the rational equations, not sampled distances.
use super::{lattice, reference::*, sketch::*};
use solidcraft_trivariate::{nurbs_body::NurbsBody, nurbs_volume::NurbsVolume};
use std::collections::{BTreeMap, BTreeSet};

// Direct finite binomial formula in the test's bounded integer domain.
// Result is homogeneous, scaled by denominator^degree. No production spline
// code, power conversion, restriction or differentiation is used here.
fn evaluate(net: &NurbsVolume, offset: usize, t: i128, denom: i128, p: Placement) -> [i128; 4] {
    let n = net.degrees[0];
    assert!(n <= 7);
    let stride = net.shape[1] * net.shape[2];
    let mut value = [0i128; 4];
    let mut bin = 1;
    for i in 0..=n {
        let weight = bin * t.pow(i as u32) * (denom - t).pow((n - i) as u32);
        let c = net.controls[i * stride + offset];
        assert_eq!(c[3], net.controls[i * stride][3]);
        assert!(c[3] > 0);
        for (sum, v) in value.iter_mut().zip(c) {
            *sum += weight * i128::from(v);
        }
        bin = bin * (n - i) as i128 / (i + 1) as i128;
    }
    let [x, y, z, w] = value;
    let [ox, oy] = p.origin.map(i128::from);
    let (x, y) = (x - ox * w, y - oy * w);
    let [a, b, d] = p.frame.map(i128::from);
    [
        a * x + b * y,
        -b * x + a * y,
        d * z,
        d * i128::from(p.scale) * w,
    ]
}

// At abscissa x/d the displacement of an active station from c is
// h*r / ((b-a)^2*d^2 + m*r), where r = (x-a*d)*(b*d-x).
fn shift(part: &Part, bends: Bends, axis: usize, c: i64, x: i128, d: i128) -> (i128, i128) {
    let tools = part
        .wells
        .iter()
        .copied()
        .enumerate()
        .map(|(i, r)| (Some(i), r))
        .chain([(None, part.side)]);
    for (well, [a, b, lo, hi]) in tools {
        if well.is_some() != (axis == 1) || (c != lo && c != hi) {
            continue;
        }
        let (a, b) = (i128::from(a) * d, i128::from(b) * d);
        if a < x && x < b {
            let (h, m) = bends.shape(well, c == hi);
            let r = (x - a) * (b - x);
            return (i128::from(h) * r, (b - a).pow(2) + i128::from(m) * r);
        }
    }
    (0, 1)
}

fn map(part: &Part, bends: Bends, p: Placement, flat: &NurbsVolume, net: &NurbsVolume) {
    assert_eq!(net.id, flat.id);
    let [n, ny, nz] = net.shape;
    assert_eq!(net.degrees, [n - 1, 1, 1]);
    assert_eq!(flat.shape, [2, ny, nz]);
    assert_eq!(net.knots[1..], flat.knots[1..]);
    for (i, k) in net.knots[0].iter().enumerate() {
        assert_eq!(k.numerator(), if i < n { 0 } else { k.denominator() });
    }
    // Degree <= p+2 after clearing the quadratic sketch denominator.
    // p+3 distinct exact roots imply the zero polynomial on this entire
    // slab. The common positive weights in the other two directions make
    // interpolation there bilinear, so these checks cover every point.
    let denom = net.degrees[0] as i128 + 2;
    for offset in 0..ny * nz {
        let [a, y, z] = BASE.local(flat.controls[offset]);
        let b = BASE.local(flat.controls[offset + ny * nz])[0];
        for t in 0..=denom {
            let v = evaluate(net, offset, t, denom, p);
            let x = (denom - t) * i128::from(a) + t * i128::from(b);
            assert_eq!(v[0] * denom, x * v[3]);
            for (axis, c) in [(1, y), (2, z)] {
                let (h, w) = shift(part, bends, axis, c, x, denom);
                assert_eq!(
                    (v[axis] - i128::from(c) * v[3]) * w,
                    v[3] * h,
                    "{} rail {offset} axis {axis}",
                    net.id
                );
            }
        }
    }
}

pub fn reference(part: &Part) -> NurbsBody {
    let f = part.compile(BASE).unwrap();
    lattice::verify(part, BASE, f.body());
    f.body().clone()
}

pub fn verify(part: &Part, bends: Bends, p: Placement, flat: &NurbsBody, body: &NurbsBody) {
    assert_eq!(body.interfaces, flat.interfaces);
    assert_eq!(body.boundary_regions, flat.boundary_regions);
    assert_eq!(body.parents.len(), flat.parents.len());
    for (a, b) in flat.parents.iter().zip(&body.parents) {
        map(part, bends, p, a, b);
    }
    seams(part, flat, body);
}

type Joint = (String, String);

// Independently account for the entire X extent of each curved/curved
// intersection by the two sketch edge IDs. Each joint may be split across
// several parents with different degrees. A mere count cannot distinguish
// a duplicate piece from a missing one.
pub fn seams(part: &Part, flat: &NurbsBody, body: &NurbsBody) -> BTreeMap<Joint, BTreeSet<usize>> {
    let mut expected = BTreeSet::new();
    for (i, &[a, b, _, end]) in part.wells.iter().enumerate() {
        for wall in ["front", "back"] {
            if wall == "back" && end > part.depth {
                continue;
            }
            for side in ["front", "back"] {
                let joint = (
                    part.id(&format!("well-{i}-{wall}")),
                    part.id(&format!("slot-{side}")),
                );
                for x in a.max(part.side[0])..b.min(part.side[1]) {
                    assert!(expected.insert((joint.clone(), x)));
                }
            }
        }
    }
    let mut degrees = BTreeMap::<Joint, BTreeSet<usize>>::new();
    let owners = |axis, role: &'static str| {
        body.boundary_regions
            .iter()
            .filter(move |r| {
                r.region.axis == axis && r.lineage.field("role").unwrap().text().unwrap() == role
            })
            .map(|r| {
                (
                    &r.region.parent_id,
                    r.lineage
                        .field("sketch_entity_id")
                        .unwrap()
                        .text()
                        .unwrap()
                        .to_owned(),
                )
            })
    };
    for (id, side) in owners(2, "pocket_wall") {
        for (parent, wall) in owners(1, "through_wall") {
            if id != parent {
                continue;
            }
            let index = flat.parents.iter().position(|v| v.id == *id).unwrap();
            let v = &flat.parents[index];
            assert_eq!(v.shape[2], 2); // the two boundary faces meet along X
            let a = BASE.local(v.controls[0])[0];
            let b = BASE.local(v.controls[4])[0];
            let joint = (wall, side.clone());
            for x in a..b {
                assert!(
                    expected.remove(&(joint.clone(), x)),
                    "unexpected {joint:?} at {x}"
                );
            }
            degrees
                .entry(joint)
                .or_default()
                .insert(body.parents[index].degrees[0]);
        }
    }
    assert!(expected.is_empty(), "missing seams: {expected:?}");
    degrees
}
