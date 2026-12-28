//! In units of the three setbacks, low means [0,1], high means [1,L].
//! A simplex vertex chart uses the barycenters of incident subsimplices.
//! Restriction to a face commutes with the construction, including the
//! terminal edge midpoints on adjacent prismatic strips.
use super::*;

fn simplex(vertices: &[Point], root: usize, bits: usize) -> Point {
    let mut sum = vertices[root].clone();
    let mut n = 1;
    for (i, p) in vertices
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != root)
        .map(|(_, p)| p)
        .enumerate()
    {
        if bits & (1 << i) != 0 {
            for k in 0..3 {
                sum[k] += &p[k];
            }
            n += 1;
        }
    }
    sum.map(|x| x / Q::from_integer(n.into()))
}

pub(super) fn partition(limit: &Point) -> Vec<Cell> {
    let unit = [Q::one(), Q::one(), Q::one()];
    let mut vertices = vec![unit.clone()];
    for a in 0..3 {
        let mut corner = unit.clone();
        corner[a] = Q::zero();
        vertices.push(corner);
    }
    // No high axis. Keep the tetrahedron x+y+z >= 2.
    let mut cells: Vec<_> = (0..vertices.len())
        .map(|i| from_fn(|b| simplex(&vertices, i, b)))
        .collect();
    for a in 0..3 {
        // One high axis. Sweep each of the three incident face quads.
        let tri: Vec<_> = vertices.iter().filter(|p| p[a].is_one()).cloned().collect();
        for i in 0..tri.len() {
            cells.push(from_fn(|b| {
                let mut p = simplex(&tri, i, b >> 1);
                if b & 1 != 0 {
                    p[a] = limit[a].clone();
                }
                p
            }));
        }
        // Two high axes. Continue exactly the low-coordinate midpoint.
        for half in 0..2 {
            cells.push(from_fn(|b| {
                from_fn(|k| {
                    let high = (b >> k) & 1;
                    if k == a {
                        Q::new(((half + high) as i64).into(), 2.into())
                    } else if high == 0 {
                        Q::one()
                    } else {
                        limit[k].clone()
                    }
                })
            }));
        }
    }
    // No skin subdivisions reach the inner box.
    cells.push(from_fn(|b| {
        from_fn(|k| {
            if b & (1 << k) == 0 {
                Q::one()
            } else {
                limit[k].clone()
            }
        })
    }));
    cells
}
