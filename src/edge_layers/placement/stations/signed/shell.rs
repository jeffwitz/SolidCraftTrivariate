//! Dual contact cells. Scale each ray to the first active contact
//! plane, then lift that surface by exactly the same profile as the
//! inner chart. The outer wall is fixed. On both ends of a ruling use
//! the same positive weight, even across a gauge change on a mitre.
use super::*;
use crate::exact::frame::simplex;

fn sector(
    rails: &[Rail],
    active: &[usize],
    kind: Finish,
    wall: usize,
    tile: &[Point3],
) -> Result<(Lift, Vec<Point3>)> {
    let spherical = rails.len() == 3 && kind == Finish::Round;
    let score = |r: &Rail, q: &Point3| {
        let [a, b] = r.axes;
        &q[a] + &q[b]
    };
    let best = rails
        .iter()
        .max_by_key(|r| tile.iter().map(|q| score(r, q)).sum::<Q>());
    let projection = |q: &Point3| -> Result<Point3> {
        let m = if spherical {
            q.iter().sum::<Q>()
        } else {
            let d = best.map_or_else(Q::one, |r| score(r, q)).max(Q::one());
            if rails.iter().any(|r| score(r, q) > d) {
                return Err("incompatible radial sector");
            }
            d
        };
        Ok(from_fn(|j| {
            if active.contains(&j) {
                &q[j] / &m
            } else {
                q[j].clone()
            }
        }))
    };
    let p = tile.iter().map(projection).collect::<Result<Vec<_>>>()?;
    let lift = match rails {
        _ if kind == Finish::Bevel => Lift::Plane,
        [] => Lift::Plane,
        [r] => Lift::Arc(r.axes, None),
        [a, b] => {
            let r = best.ok_or("missing angular sector")?;
            let k = r
                .axes
                .into_iter()
                .find(|j| !a.axes.contains(j) || !b.axes.contains(j))
                .ok_or("missing mitre")?;
            Lift::Arc(r.axes, Some(k))
        }
        [_, _, _] => {
            let mut order = [0, 1, 2];
            order.sort_by_key(|i| rails.iter().filter(|e| e.axes[1] == *i).count());
            Lift::Sphere(order)
        }
        _ => return Err("unsupported wall valence"),
    };
    if !spherical
        && !p.iter().all(|q| q[wall].is_one())
        && !rails.iter().any(|r| p.iter().all(|q| score(r, q).is_one()))
    {
        return Err("unresolved wall crease");
    }
    Ok((lift, p))
}

fn side(
    f: &Frame,
    active: &[usize],
    extent: &Point3,
    kind: Finish,
    k: usize,
    base: &[Point3],
    bisect: Option<usize>,
    out: &mut Vec<Piece>,
) -> Result<()> {
    let (lift, inner) = sector(&f.rails, active, kind, k, base)?;
    let outer: Vec<Point3> = base
        .iter()
        .map(|p| from_fn(|j| &p[j] * &extent[j]))
        .collect();
    if base.len() == 3 {
        for root in 0..3 {
            let q = from_fn(|i| simplex(if i < 4 { &inner } else { &outer }, root, i % 4));
            out.push(Piece { lift, q });
        }
    } else {
        let q: [Point3; 8] = from_fn(|i| {
            if i < 4 {
                inner[i].clone()
            } else {
                outer[i - 4].clone()
            }
        });
        // The flags at the end of a sweep bisect the projected
        // segment. Projection and bisection need not commute.
        if let Some(axis) = bisect {
            for half in 0..2 {
                let v = from_fn(|i| {
                    let lo = i & !(1 << axis);
                    let hi = lo | (1 << axis);
                    if (i >> axis) & 1 == half {
                        q[i].clone()
                    } else {
                        mul(&add(&q[lo], &q[hi]), &fraction(1, 2))
                    }
                });
                out.push(Piece { lift, q: v });
            }
        } else {
            out.push(Piece { lift, q });
        }
    }
    Ok(())
}

pub(super) fn pieces(
    f: &Frame,
    active: &[usize],
    extent: &Point3,
    kind: Finish,
    convex: bool,
) -> Result<Vec<Piece>> {
    let mut out = vec![];
    for &k in active {
        if extent[k] <= Q::one() {
            return Err("missing exterior margin");
        }
        let [i, j] = tangents(k);
        let point = |a: Q, b: Q| {
            let mut p = from_fn(|_| Q::one());
            p[i] = a;
            p[j] = b;
            p
        };
        if active.len() == 3 {
            // A kink of max(q_i + q_j) on the unit square lies on
            // u=v. A single opposite rail meets the cap at u+v=1.
            let opposite = f.rails.len() == 1 && !f.rails[0].axes.contains(&k);
            let diag = if opposite {
                [[0, 1, 2], [3, 2, 1]]
            } else {
                [[0, 1, 3], [0, 2, 3]]
            };
            let square: [_; 4] =
                from_fn(|m| point(fraction((m % 2) as i64, 1), fraction((m / 2) as i64, 1)));
            for ids in diag {
                let base = ids.map(|m| square[m].clone());
                side(f, active, extent, kind, k, &base, None, &mut out)?;
            }
        } else {
            // At a continued convex end, share each half-arc with
            // the matching triangular flag on the material side.
            let bisect = if !convex || f.rails.is_empty() {
                [i, j].iter().position(|u| active.contains(u))
            } else {
                None
            };
            let square: [_; 4] =
                from_fn(|m| point(fraction((m % 2) as i64, 1), fraction((m / 2) as i64, 1)));
            side(f, active, extent, kind, k, &square, bisect, &mut out)?;
        }
    }
    Ok(out)
}
