//! Exact boundary incidence for a face coalesced by a downstream CAD host.
//! A link is a possible continuation, never an assignment of design identity.
use super::{split_shell::affine, TensorBody};
use crate::{
    boundary_shell::{ShellControl, ShellFace},
    exact::{
        frame::{difference, Point3},
        vector::{cross3_q, dot3_q},
    },
};
use num_traits::{Signed, Zero};
use std::collections::BTreeSet;

// At a regular clamped corner the two adjacent chords are positive
// multiples of the corresponding derivatives, with a sign at upper ends.
// Check the *entire* rational surface against that plane. A planar loop
// alone is insufficient, as is a tangent plane measured on the join.
fn outward<C: ShellControl>(face: &ShellFace<C>) -> Option<Point3> {
    let [nu, nv] = face.net_shape();
    if nu < 2 || nv < 2 || face.controls.iter().any(|h| h[3].wide() <= 0) {
        return None;
    }
    let point = |i: usize, j: usize| affine(&face.controls[i * nv + j].map(ShellControl::wide));
    for (i, j) in [(0, 0), (nu - 1, 0), (0, nv - 1), (nu - 1, nv - 1)] {
        let a = point(i, j);
        let b = point(if i == 0 { 1 } else { i - 1 }, j);
        let c = point(i, if j == 0 { 1 } else { j - 1 });
        let mut n = cross3_q(&difference(&b, &a), &difference(&c, &a));
        if n.iter().all(Zero::is_zero) {
            continue;
        }
        if face.same_sense != ((i == 0) == (j == 0)) {
            n = n.map(|x| -x);
        }
        if (0..nu).all(|s| (0..nv).all(|t| dot3_q(&n, &difference(&point(s, t), &a)).is_zero())) {
            return Some(n);
        }
        return None;
    }
    None
}

impl<C: ShellControl> TensorBody<C> {
    /// Candidate pairs of planar design regions connected by a sewn edge.
    /// The common edge supplies a common point, so parallel normals suffice
    /// after proving planarity. A vertex contact, a crease or a parallel
    /// region in a separate component cannot extend a selected face.
    ///
    /// The caller still needs a persistent seed, coverage of the selected
    /// host trim, consistent integrals and exclusive assignment. No lineage,
    /// interface, face window or spline is changed.
    pub fn planar_boundary_links(&self) -> Result<BTreeSet<[usize; 2]>, &'static str> {
        self.validate_structure()?;
        let (shell, regions) = self.split_edge_shell_regions()?;
        let normals: Vec<_> = shell.faces.iter().map(outward).collect();
        let mut first: Vec<Option<usize>> = vec![None; shell.edges.len()];
        let mut links = BTreeSet::new();
        for (i, face) in shell.faces.iter().enumerate() {
            let Some(n) = &normals[i] else { continue };
            for &(edge, _) in &face.loop_edges {
                let Some(j) = first[edge].replace(i) else {
                    continue;
                };
                let Some(m) = &normals[j] else { continue };
                let (a, b) = (regions[i], regions[j]);
                if a != b && dot3_q(n, m).is_positive() && cross3_q(n, m).iter().all(Zero::is_zero)
                {
                    links.insert([a.min(b), a.max(b)]);
                }
            }
        }
        Ok(links)
    }
}
