//! Vertex-centred hexahedra of a bounded simple convex polyhedron.
//! Each plane is an inward normal and a lower bound on its dot product.
use super::{
    bezier::Q,
    frame::Point3,
    sweep::Result,
    vector::{cross3_q, dot3_q},
};
use num_traits::{Signed, Zero};
use std::collections::BTreeSet;

pub(crate) type Plane = (Point3, Q);

fn intersection(planes: [&Plane; 3]) -> Option<Point3> {
    let cof: [Point3; 3] =
        std::array::from_fn(|i| cross3_q(&planes[(i + 1) % 3].0, &planes[(i + 2) % 3].0));
    let d = dot3_q(&planes[0].0, &cof[0]);
    if d.is_zero() {
        return None;
    }
    Some(std::array::from_fn(|k| {
        (0..3).map(|i| &planes[i].1 * &cof[i][k]).sum::<Q>() / &d
    }))
}

/// The three low faces are on the incident planes in the returned order.
/// The opposite faces meet the adjacent vertex cells. Duplicate planes or
/// nonsimple vertices are refused; redundant constraints do not own faces.
pub(crate) fn dual(planes: &[Plane]) -> Result<Vec<([usize; 3], Vec<[Q; 4]>)>> {
    let mut vertices = BTreeSet::new();
    for i in 0..planes.len() {
        for j in 0..i {
            for k in 0..j {
                if let Some(p) = intersection([&planes[i], &planes[j], &planes[k]]) {
                    if planes.iter().all(|(n, b)| dot3_q(n, &p) >= *b) {
                        vertices.insert(p);
                    }
                }
            }
        }
    }
    if vertices.len() < 4 {
        return Err("empty convex fill");
    }
    let members: Vec<Vec<_>> = vertices
        .iter()
        .map(|p| {
            planes
                .iter()
                .enumerate()
                .filter_map(|(i, (n, b))| (dot3_q(n, p) == *b).then_some(i))
                .collect()
        })
        .collect();
    let active = |i: &usize| members.iter().filter(|v| v.contains(i)).count() >= 3;
    let mut cells = Vec::new();
    for v in &members {
        let mut ids: [usize; 3] = v
            .iter()
            .copied()
            .filter(active)
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "non-simple fill")?;
        let [a, b, c] = ids.map(|j| &planes[j].0);
        if dot3_q(a, &cross3_q(b, c)).is_negative() {
            ids.swap(0, 1)
        }
        let mut net = vec![];
        for mask in 0..8 {
            // Mean of vertex, edge, face or full polytope respectively.
            let mut h: [Q; 4] = std::array::from_fn(|_| Q::zero());
            for (p, incident) in vertices.iter().zip(&members) {
                if (0..3).all(|i| mask & (4 >> i) != 0 || incident.contains(&ids[i])) {
                    for k in 0..3 {
                        h[k] += &p[k];
                    }
                    h[3] += Q::from_integer(1.into());
                }
            }
            net.push([
                &h[0] / &h[3],
                &h[1] / &h[3],
                &h[2] / &h[3],
                Q::from_integer(1.into()),
            ]);
        }
        cells.push((ids, net));
    }
    Ok(cells)
}
