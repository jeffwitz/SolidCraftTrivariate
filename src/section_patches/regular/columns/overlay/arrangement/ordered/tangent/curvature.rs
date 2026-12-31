//! Near a true closing angle a positive determinant must recover in both
//! in-plane directions, even when both first jets already agree. Change
//! only the interior mixed derivative of a free, planar end cap.
use super::*;
use crate::{
    exact::spline_tensor::index,
    nurbs_volume::{rational, WideNurbsVolume as Parent},
};
use restore::point2;
type H4 = [Q; 4];

/// Factor in the clamped second derivative. The first two knot distances
/// can differ when a span has been bisected with a simple knot.
fn factor(p: &Parent, axis: usize, high: bool) -> Q {
    let n = p.degrees[axis];
    let knots = &p.knots[axis];
    let get = |j| {
        rational(if high {
            knots[p.shape[axis] - j]
        } else {
            knots[n + j]
        })
    };
    let origin = get(0);
    Q::new((n - 1).into(), n.into()) * (get(1) - &origin) / (get(2) - origin)
}

// Write L for signed distance to the common tangent up to a constant
// scale. The two first nonzero Jacobian coefficients must have the same
// sign. Choose the middle of the allowed interval for L(X_uv). In control
// coordinates all common physical speeds and first knot widths cancel.
fn mixed(p: &Parent, net: &[H4], corner: [bool; 3]) -> Result<Option<(usize, P)>> {
    let at = |i, j| {
        index(
            p.shape,
            std::array::from_fn(|k| {
                let d = [i, j, 0][k];
                if corner[k] {
                    p.shape[k] - 1 - d
                } else {
                    d
                }
            }),
        )
    };
    let [o, u, v, w, f, g] =
        [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2)].map(|(i, j)| &net[at(i, j)]);
    if [u, v, w, f, g]
        .iter()
        .any(|h| &h[2] * &o[3] != &o[2] * &h[3])
    {
        return Err("nonplanar transition cap".into());
    }
    let base = point2(o);
    let offset = |h: &H4| planar::sub(&point2(h), &base);
    let e = offset(u);
    let d = offset(v);
    let dot = planar::dot(&e, &d);
    if !dot.is_positive() || !planar::cross2(&e, &d).is_zero() {
        return Ok(None);
    }
    let distance = |h: &H4| planar::cross2(&e, &offset(h));
    let fraction = dot / norm(&e);
    let a = factor(p, 0, corner[0]) * &fraction * &v[3] * &f[3] * distance(f) / (&u[3] * &w[3]);
    let b = factor(p, 1, corner[1]) * &u[3] * &g[3] * distance(g) / (&fraction * &v[3] * &w[3]);
    if a == b {
        return Err("transition needs distinct second derivatives".into());
    }
    let current = distance(w);
    if a.clone().min(b.clone()) < current && current < a.clone().max(b.clone()) {
        return Ok(None);
    }
    let gain = ((a + b) / Q::from_integer(2.into()) - current) / norm(&e);
    Ok(Some((at(1, 1), [-&e[1] * &gain, &e[0] * &gain])))
}

pub(super) fn balance(body: &mut WideNurbsBody, edits: &station::Edits) -> Result<bool> {
    let mut changed = false;
    for p in &mut body.parents {
        if p.degrees[0] < 2 || p.degrees[1] < 2 {
            continue;
        }
        let sides: Vec<_> = edits
            .values()
            .filter(|s| s.views.iter().any(|r| r.parent_id == p.id))
            .collect();
        if sides.is_empty() {
            continue;
        }
        // With two contacts the two mixed jets can share a quadratic
        // pole. Separate their supports by exact knot insertion before
        // applying either correction. Both end planes must move alike.
        if sides.iter().filter(|s| s.exterior).count() > 1 {
            for axis in 0..2 {
                if p.shape[axis] == 3 {
                    let mid = crate::nurbs_volume::stored_ratio(Q::new(1.into(), 2.into()))
                        .map_err(|_| "contact split")?;
                    *p = p
                        .insert_knot(axis, mid, 1)
                        .map_err(|_| "coupled contact insertion")?;
                    changed = true;
                }
            }
        }
        let mut net: Vec<_> = p
            .controls
            .iter()
            .map(|h| h.map(|x| Q::from_integer(x.into())))
            .collect();
        let mut moves = BTreeMap::new();
        for corner in (0..8).map(|v| [0, 1, 2].map(|i| v & (1 << i) != 0)) {
            let pos = std::array::from_fn(|i| if corner[i] { p.shape[i] - 1 } else { 0 });
            let h = &net[index(p.shape, pos)];
            let level = &h[2] / &h[3];
            if !sides
                .iter()
                .any(|s| s.tip == point2(h) && s.intervals.iter().any(|r| r.contains(&level)))
            {
                continue;
            }
            if let Some((j, delta)) = mixed(p, &net, corner)? {
                if body
                    .interfaces
                    .iter()
                    .flat_map(|i| [&i.first, &i.second])
                    .any(|r| r.parent_id == p.id && r.axis == 2 && r.upper == corner[2])
                {
                    return Err("transition cannot edit a shared cap".into());
                }
                if moves.insert(j, delta).is_some() {
                    return Err("coupled transition cap controls".into());
                }
            }
        }
        if !moves.is_empty() {
            for (j, d) in moves {
                let w = net[j][3].clone();
                for i in 0..2 {
                    net[j][i] += &d[i] * &w;
                }
            }
            *p = p
                .replace_controls_exact(&net)
                .map_err(|e| format!("transition cap storage: {e:?}"))?;
            changed = true;
        }
    }
    Ok(changed)
}
