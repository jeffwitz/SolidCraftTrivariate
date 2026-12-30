//! In a support collar let q run from zero on the radius station
//! to one on the support. A contact plane is q_i + q_j = 1.
//! Build a conforming guide complex. The section lift is separate.
use super::*;
use crate::exact::frame::simplex;

fn axes(mask: usize) -> Point3 {
    from_fn(|j| {
        if mask & (1 << j) == 0 {
            Q::zero()
        } else {
            Q::one()
        }
    })
}

fn flag(vertices: &[Point3], lift: Lift, out: &mut Vec<Piece>) {
    for root in 0..vertices.len() {
        let q = from_fn(|bits| simplex(vertices, root, bits));
        out.push(Piece { q, lift });
    }
}

fn sweep(tri: [usize; 3], axis: usize, split: bool, lift: Lift, out: &mut Vec<Piece>) {
    let v = tri.map(axes);
    for root in 0..3 {
        for half in 0..=usize::from(split) {
            let q = from_fn(|bits| {
                let mut p = simplex(&v, root, bits >> 1);
                p[axis] = fraction((half + (bits & 1)) as i64, 1 + i64::from(split));
                p
            });
            out.push(Piece { q, lift });
        }
    }
}

fn product(active: &[usize], out: &mut Vec<Piece>) {
    for i in 0..1 << active.len() {
        let q = from_fn(|bits| {
            let mut p = axes(bits);
            for (j, &k) in active.iter().enumerate() {
                p[k] = fraction((((i >> j) & 1) + ((bits >> k) & 1)) as i64, 2);
            }
            p
        });
        out.push(Piece {
            q,
            lift: Lift::Plane,
        });
    }
}

pub(super) fn split(
    active: &[usize],
    rails: &[Rail],
    diagonal: bool,
    kind: Finish,
) -> Result<Vec<Piece>> {
    let mut out = vec![];
    let lift = |x| {
        if kind == Finish::Round {
            x
        } else {
            Lift::Plane
        }
    };
    match rails {
        [] if active.len() == 3 && diagonal => {
            // The same minimum-to-maximum diagonal on every square.
            for i in 0..3 {
                for j in 0..3 {
                    if i != j {
                        flag(
                            &[0, 1 << i, (1 << i) | (1 << j), 7].map(axes),
                            Lift::Plane,
                            &mut out,
                        );
                    }
                }
            }
        }
        [] if active.len() == 2 && diagonal => {
            for &i in active {
                let d = 3 - active[0] - active[1];
                sweep([0, 1 << i, 7 ^ (1 << d)], d, false, Lift::Plane, &mut out);
            }
        }
        [] => product(active, &mut out),
        [a] => {
            let [u, v] = a.axes;
            let (i, j, k) = (1 << u, 1 << v, 1 << (3 - u - v));
            let map = lift(Lift::Arc([u, v], None));
            if active.len() == 3 && diagonal {
                // Cone the opposite end and the two triangles of the strip.
                for t in [[0, k, k | i, k | j], [0, i, j, k | j], [0, i, k | i, k | j]] {
                    flag(&t.map(axes), map, &mut out);
                }
            } else {
                sweep([0, i, j], 3 - u - v, active.len() == 3, map, &mut out);
            }
        }
        [a, b] => {
            // A shared mitre is the diagonal of the two collars.
            let common = a
                .axes
                .into_iter()
                .find(|j| b.axes.contains(j))
                .ok_or("missing mitre")?;
            for rail in rails {
                let [x, y] = rail.axes;
                let other = 3 - x - y;
                let r = 3 - common - other;
                let t = [0, 1 << r, 7 ^ (1 << common), 1 << common].map(axes);
                flag(&t, lift(Lift::Arc([x, y], Some(r))), &mut out);
            }
        }
        [_, _, _] => {
            let mut v = [0, 1, 2, 4].map(axes);
            if kind == Finish::Round {
                let mut order = [0, 1, 2];
                order.sort_by_key(|i| rails.iter().filter(|e| e.axes[1] == *i).count());
                flag(&v, Lift::Sphere(order), &mut out);
            } else {
                // All three planes meet at (1/2,1/2,1/2).
                // A separate tip cut would discard this second simplex.
                flag(&v, Lift::Plane, &mut out);
                v[0] = from_fn(|_| fraction(1, 2));
                flag(&v, Lift::Plane, &mut out);
            }
        }
        _ => return Err("unsupported collar valence"),
    }
    Ok(out)
}
