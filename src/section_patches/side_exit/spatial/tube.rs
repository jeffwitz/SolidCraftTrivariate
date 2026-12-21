//! Inner ring. On a sector with one first-hit plane the lift is affine
//! at fixed t, including along the radial seam where two planes tie.
use super::{atlas, q, xy, Arc, Certified, Point, Result, Sweep, Q};
use crate::{
    analysis_annulus::Side,
    exact::{planar::lerp, sweep},
    nurbs_volume::NurbsVolume,
    section_patches::native::knots,
    tolerance::SHARED_MAX_KAPPA,
};

fn certify(
    s: &Sweep<'_>,
    rows: &[crate::exact::speed::Net],
    axis: usize,
    layers: usize,
) -> Result<Option<Vec<sweep::Proof>>> {
    let mut proofs = vec![];
    for pair in rows.windows(2) {
        let mut lo = s.req.size[2].clone();
        let mut hi = q(0);
        for h in pair.iter().flatten() {
            let d = s.map.depth(&xy(h))[axis].clone();
            lo = lo.min(d.clone());
            hi = hi.max(d);
        }
        let range = [lo, hi].map(|z| z / q(layers));
        let proof = match sweep::certify_spatial(
            &pair[0],
            &pair[1],
            &s.map.v,
            axis,
            range,
            &q(SHARED_MAX_KAPPA),
        ) {
            Err(sweep::OBLIQUE_QUALITY) => return Ok(None),
            other => other?,
        };
        proofs.extend(std::iter::repeat_n(proof, layers));
    }
    Ok(Some(proofs))
}

fn sector(
    s: &Sweep<'_>,
    arc: &Arc,
    ends: [Point; 2],
    layers: usize,
    out: &mut Certified,
) -> Result<(NurbsVolume, usize)> {
    let [a, b] = &ends;
    let middle = s.map.depth(&lerp(a, b, &(q(1) / q(2))));
    let axis = (0..3).min_by_key(|&i| &middle[i]).unwrap();
    // The active region is an intersection of half planes. Containment
    // of both control hulls proves containment for the full ruled sector.
    let [inner, outer] = sweep::paired(&arc.net, a, b)?;

    let stations: Vec<_> = (0..=layers).map(|i| q(i) / q(layers)).collect();
    for h in inner.iter().chain(&outer) {
        let times = s.map.depth(&xy(h));
        if times.iter().any(|z| z < &times[axis]) {
            return Err("spatial sector straddles first hit");
        }
    }
    // Refinement introduces no new parent or extra boundary. Radial
    // knots need not match across a seam: the common trace stays affine.
    for count in [1, 2, 4] {
        if out.bounds.len() + count * layers > super::MAX_EXTRACTED_CELLS {
            break;
        }
        let radial: Vec<_> = (0..=count).map(|i| q(i) / q(count)).collect();
        let rows: Vec<Vec<[Q; 3]>> = radial
            .iter()
            .map(|u| {
                inner
                    .iter()
                    .zip(&outer)
                    .map(|(x, y)| std::array::from_fn(|i| &x[i] + u * (&y[i] - &x[i])))
                    .collect()
            })
            .collect();
        let Some(proofs) = certify(s, &rows, axis, layers)? else {
            continue;
        };
        let mut net = vec![];
        for h in rows.iter().flatten() {
            let d = &s.map.depth(&xy(h))[axis];
            for t in &stations {
                let z = d * t * &h[2];
                net.push([
                    &h[0] + &s.map.v[0] * &z,
                    &h[1] + &s.map.v[1] * &z,
                    z,
                    h[2].clone(),
                ]);
            }
        }
        let n = inner.len() - 1;
        let p = atlas::parent(
            format!("corridor_{}", out.body.parents.len()),
            [1, n, 1],
            [
                knots(&radial, 1)?,
                knots(&[q(0), q(1)], n)?,
                knots(&stations, 1)?,
            ],
            &net,
        )?;
        out.bounds.extend(proofs);
        return Ok((p, axis));
    }
    Err(sweep::OBLIQUE_QUALITY)
}

pub(super) fn build(
    s: &Sweep<'_>,
    polygon: &[Point],
    arcs: &[Arc],
    sides: &[Side],
    layers: usize,
    out: &mut Certified,
) -> Result<()> {
    let mut hits = [false; 3];
    for (arc, side) in arcs.iter().zip(sides) {
        let edge = side.edge;
        let ends = side
            .bounds
            .each_ref()
            .map(|u| lerp(&polygon[edge], &polygon[(edge + 1) % polygon.len()], u));
        let (p, axis) = sector(s, arc, ends, layers, out)?;
        hits[axis] = true;
        atlas::wall(out, &p, &s.cycle, arc)?;
        out.stock(s.req.stock, atlas::side(&p, 2, false)?, (2, false));
        out.stock(
            s.req.stock,
            atlas::side(&p, 2, true)?,
            (axis, axis == 2 || s.map.v[axis] > q(0)),
        );
        out.body.parents.push(p);
    }
    if hits != s.active.0 {
        return Err("incomplete spatial exit");
    }
    atlas::close_ring(out, arcs.len())
}
