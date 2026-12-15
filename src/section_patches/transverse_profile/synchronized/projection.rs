//! Constant-projection NURBS spans close a graph pair. At such an event
//! a parent side can carry both internal joins and pieces of the cut wall.
use super::*;
use crate::nurbs_body::geometry::{contains, q, FacePiece};

pub(super) struct Wall {
    pub x: Q,
    pub range: [Q; 2],
    id: String,
}

pub(super) fn wall(p: &[[Q; 3]], id: &str) -> Result<Option<Wall>> {
    let x = &p[0][0] / &p[0][2];
    if p.iter().any(|h| h[0] != &x * &h[2]) {
        return Ok(None);
    }
    let mut y = p.iter().map(|h| &h[1] / &h[2]).collect::<Vec<_>>();
    if y[0] > y[y.len() - 1] {
        y.reverse();
    }
    if y[0] == y[y.len() - 1] || y.windows(2).any(|w| w[0] > w[1]) {
        return Err("crossing_invalid_wall");
    }
    Ok(Some(Wall {
        x,
        range: [y[0].clone(), y[y.len() - 1].clone()],
        id: id.into(),
    }))
}

pub(super) fn exposed(
    body: &mut NurbsBody,
    face: &FacePiece,
    s: &[Sweep; 2],
    floor: &Q,
) -> Result<bool> {
    let region = &face.region;
    let joins = body
        .interfaces
        .iter()
        .flat_map(|i| [&i.first, &i.second])
        .filter(|v| contains(region, v))
        .collect::<Vec<_>>();
    if joins.iter().any(|r| *r == region) {
        return Ok(true);
    }
    let x = &face.corners[0][0];
    let walls = s
        .iter()
        .enumerate()
        .flat_map(|(i, a)| a.walls.iter().flatten().map(move |w| (i, w)))
        .filter(|(_, w)| &w.x == x)
        .collect::<Vec<_>>();
    if walls.is_empty() || face.corners.iter().any(|v| &v[0] != x) {
        return Ok(!joins.is_empty());
    }
    let frame = face.affine.as_ref().ok_or("crossing_nonaffine_event")?;
    let grid = [0, 1].map(|k| {
        let mut v = region.domain[k].to_vec();
        v.extend(joins.iter().flat_map(|r| r.domain[k]));
        v.sort_by_key(|r| q(*r));
        v.dedup();
        v
    });
    for a in grid[0].windows(2) {
        for b in grid[1].windows(2) {
            let mut tile = region.clone();
            tile.domain = [[a[0], a[1]], [b[0], b[1]]];
            if joins.iter().any(|r| contains(r, &tile)) {
                continue;
            }
            let bounds = [0, 1].map(|j| {
                let uv = [0, 1].map(|k| {
                    let [lo, hi] = region.domain[k].map(q);
                    (q(tile.domain[k][j]) - &lo) / (hi - lo)
                });
                frame.point(&uv)
            });
            let mut candidates = walls.iter().filter(|(i, w)| {
                let k = 2 - *i;
                bounds.iter().all(|pt| {
                    w.range[0] <= pt[k] && pt[k] <= w.range[1] && (*i == 0 || &pt[2] >= floor)
                })
            });
            let &(i, w) = candidates.next().ok_or("crossing_unpaired_seam")?;
            if candidates.next().is_some() {
                return Err("crossing_ambiguous_wall");
            }
            body.boundary_regions.push(DesignBoundaryRegion {
                region: tile,
                feature: format!("feature/{}/wall", s[i].contour),
                lineage: object([
                    ("operation_id", Json::String(s[i].op.clone())),
                    ("role", Json::String("pocket_wall".into())),
                    ("sketch_entity_id", Json::String(w.id.clone())),
                ]),
                metadata: object([]),
            });
        }
    }
    Ok(true)
}
