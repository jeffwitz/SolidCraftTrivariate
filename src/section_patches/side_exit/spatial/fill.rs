//! Outside a polygon edge, intersect the box with the projected angular
//! wedge and the exterior halfspace. All three cuts are parallel to v.
use super::{atlas, q, sub, Certified, Point, Point3, Result, Sweep, MAX_EXTRACTED_CELLS};
use crate::{
    analysis_annulus::Side,
    exact::{
        convex::{dual, Plane},
        planar::dot,
        regular,
    },
    nurbs_body::geometry::{corner_key, full_orientation, pieces, FacePiece},
    nurbs_interface::BoundaryRegion,
    nurbs_volume::NurbsVolume,
    section_patches::native::{knots, ratio},
    tolerance::SHARED_MAX_KAPPA,
};
use std::collections::BTreeMap;

// Order of the clipping planes: three invariant cuts, then stock pairs.
const START: usize = 0;
const END: usize = 1;
const TUBE: usize = 2;
const BOX: usize = 3;
fn planes(s: &Sweep<'_>, a: &Point, b: &Point) -> Vec<Plane> {
    let left = |p: &Point, r: &Point| {
        let [x, y] = sub(r, p);
        let n = [-y, x];
        ([n[0].clone(), n[1].clone(), -dot(&n, &s.map.v)], dot(&n, p))
    };
    let mut list = vec![left(&s.center, a), left(b, &s.center), left(b, a)];
    for i in 0..3 {
        let n = std::array::from_fn(|j| q(usize::from(i == j)));
        list.push((n.clone(), q(0)));
        list.push((n.map(|x| -x), -&s.req.size[i]));
    }
    list
}

// A bilinear outer wall is quartered by the dual. Its angular station
// need not coincide with a chart break. Intersect the two clocks exactly.
fn seam(
    out: &mut Certified,
    face: &BoundaryRegion,
    ids: [usize; 3],
    sides: &[Side],
    edge: usize,
) -> Result<()> {
    let axes: Vec<_> = ids.into_iter().filter(|&j| j != TUBE).collect();
    let swap = axes[0] >= BOX;
    let u = usize::from(swap);
    let back = axes[u] == END;
    if !(axes[u] == START || back) || axes[1 - u] < BOX {
        return Err("invalid tube fill");
    }
    let far = axes[1 - u] != BOX + 2 * 2;
    let half = q(1) / q(2);
    for (i, s) in sides.iter().enumerate().filter(|(_, s)| s.edge == edge) {
        let [a, b] = &s.bounds;
        let (lo, hi) = if back {
            (a.max(&half), b)
        } else {
            (a, b.min(&half))
        };
        if lo >= hi {
            continue;
        }
        let mut first = atlas::side(&out.body.parents[i], 0, true)?;
        first.domain[0] = [ratio(&((lo - a) / (b - a)))?, ratio(&((hi - a) / (b - a)))?];
        first.domain[1][usize::from(!far)] = ratio(&half)?;
        let mut second = face.clone();
        let [x, y] = if back {
            [q(1) - hi, q(1) - lo]
        } else {
            [lo.clone(), hi.clone()]
        };
        second.domain[u] = [ratio(&(q(2) * x))?, ratio(&(q(2) * y))?];
        out.link(first, second, swap, back, far);
    }
    Ok(())
}

type Open = BTreeMap<[Point3; 4], FacePiece>;
fn join(out: &mut Certified, open: &mut Open, face: FacePiece) -> Result<()> {
    let key = corner_key(&face);
    if let Some(other) = open.remove(&key) {
        let o = full_orientation(&other, &face).ok_or("incompatible dual faces")?;
        out.link(
            other.region,
            face.region,
            o.swap,
            o.flip_first,
            o.flip_second,
        );
    } else {
        open.insert(key, face);
    }
    Ok(())
}

// A wedge can be very long in the extrusion direction but thin at one
// stock edge. Balance its local coordinates by exact knot insertion, not
// by moving a boundary. The original six traces retain their domains.
fn balance(p: NurbsVolume, out: &mut Certified) -> Result<NurbsVolume> {
    let cap = q(SHARED_MAX_KAPPA);
    let original = match regular::certify(p.degrees, &p.controls, &cap) {
        Ok(proof) => {
            out.bounds.push(proof);
            return Ok(p);
        }
        Err(reason) => reason,
    };
    let half = ratio(&(q(1) / q(2)))?;
    // One or two axes only. Halving all three changes size, not shape.
    'trial: for axes in [1, 2, 4, 3, 5, 6] {
        let mut refined = p.clone();
        for axis in 0..3 {
            if axes & (1 << axis) != 0 {
                let Ok(next) = refined.insert_knot(axis, half, 1) else {
                    continue 'trial;
                };
                refined = next;
            }
        }
        let Ok(cells) = refined.extract_bezier() else {
            continue;
        };
        if cells.len() + out.bounds.len() > MAX_EXTRACTED_CELLS {
            break;
        }
        let mut bounds = vec![];
        for cell in cells {
            let Ok(proof) = regular::certify(cell.block.degrees, &cell.block.controls, &cap) else {
                continue 'trial;
            };
            bounds.push(proof);
        }
        out.bounds.extend(bounds);
        return Ok(refined);
    }
    Err(original)
}

pub(super) fn build(
    s: &Sweep<'_>,
    polygon: &[Point],
    sides: &[Side],
    out: &mut Certified,
) -> Result<()> {
    let mut open = Open::new();
    let single = knots(&[q(0), q(1)], 1)?;
    for (edge, a) in polygon.iter().enumerate() {
        let b = &polygon[(edge + 1) % polygon.len()];
        for (i, (ids, net)) in dual(&planes(s, a, b))?.into_iter().enumerate() {
            if out.bounds.len() >= MAX_EXTRACTED_CELLS {
                return Err("spatial fill budget");
            }
            let p = atlas::parent(
                format!("fill_{edge}_{i}"),
                [1; 3],
                std::array::from_fn(|_| single.clone()),
                &net,
            )?;
            let faces = pieces(&p)?;
            let p = balance(p, out)?;
            for f in faces {
                let j = ids[f.region.axis];
                if f.region.upper || j < TUBE {
                    join(out, &mut open, f)?;
                } else if j == TUBE {
                    seam(out, &f.region, ids, sides, edge)?;
                } else {
                    out.stock(s.req.stock, f.region, ((j - BOX) / 2, (j - BOX) % 2 == 1));
                }
            }
            out.body.parents.push(p);
        }
    }
    if !open.is_empty() {
        return Err("open convex fill");
    }
    Ok(())
}
