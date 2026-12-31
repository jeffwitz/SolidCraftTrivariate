//! Carry a split arc endpoint around its topological star. A third
//! column can touch the split without itself owning a span of that arc.
use super::*;
use crate::{nurbs_body::transport, nurbs_interface::BoundaryRegion, nurbs_volume::rational};

type Key = (String, P);
pub(super) type Stars<'a> = BTreeMap<String, Vec<(P, &'a station::Station)>>;

fn normal(r: &BoundaryRegion) -> Q {
    if r.upper {
        Q::one()
    } else {
        Q::zero()
    }
}

pub(super) fn positions(t: &P, r: &BoundaryRegion) -> Option<Q> {
    if r.axis == 2 || t[r.axis] != normal(r) {
        return None;
    }
    let x = &t[1 - r.axis];
    let [a, b] = r.domain[0].map(rational);
    (x >= &a && x <= &b).then(|| x.clone())
}

// The input template is still straight in height. A transported endpoint
// has to be the very same material point before any motion.
fn coordinate(body: &WideNurbsBody, (name, t): &Key) -> Result<P> {
    let patch = body
        .parents
        .iter()
        .find(|p| p.id == *name)
        .ok_or("lost endpoint owner")?;
    let [u, v] = t.clone();
    let [x, y, _] = patch
        .evaluate_rational([u, v, Q::zero()])
        .map_err(|_| "missing anchor position")?
        .point;
    Ok([x, y])
}

fn neighbours(body: &WideNurbsBody, (name, t): &Key) -> Result<Vec<Key>> {
    let mut connections = vec![];
    for link in &body.interfaces {
        for (r, partner, forward) in [
            (&link.first, &link.second, true),
            (&link.second, &link.first, false),
        ] {
            if r.parent_id != *name {
                continue;
            }
            let Some(x) = positions(t, r) else {
                continue;
            };
            let Some((0, u)) = transport(link, forward, 0, &x) else {
                return Err("unsupported column end orientation".into());
            };
            if partner.axis == 2 {
                return Err("transition reaches a cap".into());
            }
            let mut to = [Q::zero(), Q::zero()];
            to[partner.axis] = normal(partner);
            to[1 - partner.axis] = u;
            connections.push((partner.parent_id.clone(), to));
        }
    }
    Ok(connections)
}

pub(super) fn collect<'a>(body: &WideNurbsBody, edits: &'a station::Edits) -> Result<Stars<'a>> {
    let mut stars = Stars::new();
    for s in edits.values() {
        let mut visited = BTreeSet::<Key>::new();
        for r in &s.views {
            if r.axis == 2 {
                return Err("transition carrier on a cap".into());
            }
            for t in r.domain[0].map(rational) {
                let mut x = [Q::zero(), Q::zero()];
                x[r.axis] = normal(r);
                x[1 - r.axis] = t;
                let key = (r.parent_id.clone(), x);
                let target = coordinate(body, &key)?;
                if norm(&s.displacement(&target)?).is_zero() {
                    continue;
                }
                let mut stack = vec![key];
                let mut owners = BTreeSet::new();
                let mut reached = vec![];
                while let Some(k) = stack.pop() {
                    if !visited.insert(k.clone()) {
                        continue;
                    }
                    if coordinate(body, &k)? != target {
                        return Err("inconsistent wall endpoint".into());
                    }
                    // On an oriented, regular section each parent has at
                    // most one local address for a given section point.
                    if !owners.insert(k.0.clone()) {
                        return Err("ambiguous closure of transition star".into());
                    }
                    stack.extend(neighbours(body, &k)?);
                    reached.push(k);
                }
                // Even if all incident blocks own a piece of this arc, a
                // transverse separator can be only part of a longer wall.
                // Its moving endpoint needs its own closed chord. Leave
                // interior points on an opposite, unsplit arc alone.
                for (id, t) in reached {
                    let interior = s.views.iter().any(|q| {
                        q.parent_id == id
                            && positions(&t, q).is_some_and(|x| {
                                let [a, b] = q.domain[0].map(rational);
                                a < x && x < b
                            })
                    });
                    if !interior {
                        stars.entry(id).or_default().push((t, s));
                    }
                }
            }
        }
    }
    Ok(stars)
}
