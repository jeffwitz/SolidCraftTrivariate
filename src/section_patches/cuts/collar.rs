//! Open the holes on a polygonal core. The outer collar is independent
//! of the positions of the hole spokes. All artificial walls are cuts.
use super::*;
use crate::exact::planar;
use crate::section_patches::{coons, Piece};
use num_traits::Signed;

fn edges(points: &[P]) -> impl Iterator<Item = (&P, &P)> {
    points.iter().zip(points.iter().cycle().skip(1))
}

// Convex simple rim, checked on the actual controls. Each piece must
// stay on the outer side of its chord. The original loop already has
// a simplicity certificate. Only use the polygon to propose a collar.
fn convex(rim: &Contour, points: &[P]) -> bool {
    let sign = planar::signed_area(points).signum();
    if sign.is_zero() {
        return false;
    }
    let parts: Vec<_> = rim
        .pieces
        .iter()
        .enumerate()
        .map(|(i, p)| (p.controls.clone(), i, [Q::zero(), Q::one()]))
        .collect();
    edges(points).enumerate().all(|(i, (a, b))| {
        coons::smooth_at(&parts, i)
            && points
                .iter()
                .all(|q| q == a || q == b || planar::orient(a, b, q).signum() == sign)
            && rim.pieces[i]
                .controls
                .iter()
                .all(|h| planar::orient(a, b, &affine(h)).signum() != sign)
    })
}

pub(crate) struct Frame {
    rim: Contour,
    inner: Contour,
    spokes: Vec<Cut>,
}

impl Frame {
    pub(crate) fn plan(
        &self,
        original: &[Contour],
        outward: bool,
        junctions: bool,
        dyadic: bool,
    ) -> Result<(Vec<Contour>, Vec<Cut>), &'static str> {
        let mut cs = original.to_vec();
        cs[0] = self.inner.clone();
        let (mut cuts, _) = finish_ring(
            &mut cs,
            vec![],
            outward,
            junctions,
            dyadic,
            None,
            Placement::Projected,
        )?;
        // The core separator and ring spokes can split polygon edges.
        // Install each resulting subinterval, never the unsplit surrogate.
        for p in &cs[0].pieces {
            cuts.push(Cut {
                from: affine(&p.controls[0]),
                to: affine(p.controls.last().ok_or("empty core segment")?),
            })
        }
        cuts.extend_from_slice(&self.spokes);
        cs[0] = self.rim.clone();
        Ok((cs, cuts))
    }
}

pub(crate) fn frames(original: &[Contour]) -> Vec<Frame> {
    if original.len() < 2 || original[0].pieces.iter().any(|p| p.controls.len() < 3) {
        return vec![];
    }
    let mut cs = vec![original[0].clone()];
    split_convex_arcs(&mut cs);
    let rim = &cs[0];
    let points: Vec<_> = rim.pieces.iter().map(|p| affine(&p.controls[0])).collect();
    if !convex(rim, &points) {
        return vec![];
    }
    let centre: P = std::array::from_fn(|i| {
        points.iter().map(|p| &p[i]).sum::<Q>() / Q::from_integer(points.len().into())
    });
    let holes: Vec<_> = original[1..]
        .iter()
        .flat_map(|c| &c.pieces)
        .flat_map(|p| &p.controls)
        .map(affine)
        .collect();
    let sign = planar::signed_area(&points).signum();
    let mut out = vec![];
    // Dyadic thicknesses are a proposal budget, not acceptance thresholds.
    for denom in [4, 8, 16, 32] {
        let t = Q::new(1.into(), denom.into());
        let core: Vec<_> = points
            .iter()
            .map(|p| planar::lerp(p, &centre, &t))
            .collect();
        if !edges(&core).all(|(a, b)| {
            holes
                .iter()
                .all(|p| planar::orient(a, b, p).signum() == sign)
        }) {
            continue;
        }
        let inner = Contour {
            pieces: edges(&core)
                .map(|(a, b)| Piece {
                    controls: segment(a, b),
                    entity: String::new(),
                    source: None,
                    corner_profile: false,
                })
                .collect(),
        };
        let spokes = points
            .iter()
            .zip(core)
            .map(|(p, to)| Cut {
                from: p.clone(),
                to,
            })
            .collect();
        out.push(Frame {
            rim: rim.clone(),
            inner,
            spokes,
        })
    }
    out
}
