//! Orthogonal pocket with a backing rectangle tiled in both tangent
//! directions. Index-space occupancy is checked by the existing Cartesian
//! constructor; the physical coordinates are monotone exact plane lists.
use super::*;
use crate::{
    constraint_system::Ratio,
    incidence::{enumerate_faces, BlockSide},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    orthogonal_program::{build_orthogonal_program, BoxFeature, BoxOp, OrthogonalProgram},
};
use std::collections::BTreeMap;

pub(super) fn rectangle(
    profile: &Json,
    extent: &[[Q; 2]; 2],
) -> Result<BTreeMap<(usize, usize), String>> {
    let mut sides = BTreeMap::new();
    for row in profile.field("nurbs_entities")?.items()? {
        let data = row.field("controls")?.items()?;
        let points = data
            .iter()
            .map(|p| {
                let [x, y, w] = p.items()? else {
                    return Err("transverse_profile_control_shape");
                };
                let w = w.number::<i64>()?;
                if w <= 0 {
                    return Err("transverse_profile_weight_nonpositive");
                }
                Ok([
                    Q::new(x.number::<i64>()?.into(), w.into()),
                    Q::new(y.number::<i64>()?.into(), w.into()),
                ])
            })
            .collect::<Result<Vec<_>>>()?;
        let mut found = false;
        for k in 0..2 {
            for s in 0..2 {
                if !points.iter().all(|p| p[k] == extent[k][s]) {
                    continue;
                }
                let t = 1 - k;
                let Some((a, b)) = points.first().zip(points.last()) else {
                    return Err("transverse_profile_empty_span");
                };
                let inc = a[t] < b[t];
                let pair = if inc { [&a[t], &b[t]] } else { [&b[t], &a[t]] };
                if pair != [&extent[t][0], &extent[t][1]]
                    || !points.windows(2).all(|p| {
                        if inc {
                            p[0][t] <= p[1][t]
                        } else {
                            p[0][t] >= p[1][t]
                        }
                    })
                {
                    continue;
                }
                if sides
                    .insert((k, s), row.field("id")?.text()?.to_string())
                    .is_some()
                {
                    return Err("transverse_profile_backing_chart_unsupported");
                }
                found = true;
            }
        }
        if !found {
            return Err("transverse_profile_backing_chart_unsupported");
        }
    }
    if sides.len() != 4 {
        return Err("transverse_profile_backing_chart_unsupported");
    }
    Ok(sides)
}
pub(super) fn slab(rect: &Bounds, id: &str, depth: &Q, profile: &Json) -> Result<NurbsBody> {
    tiled(rect, id, depth, profile, None)
}
pub(super) fn tiled(
    rect: &Bounds,
    id: &str,
    depth: &Q,
    profile: &Json,
    mid: Option<Q>,
) -> Result<NurbsBody> {
    let footprint = [profile_bounds(profile, 0)?, profile_bounds(profile, 1)?];
    let edges = rectangle(profile, &footprint)?;
    if (0..2).any(|k| footprint[k][0] <= rect[k][0] || footprint[k][1] >= rect[k][1]) {
        return Err("transverse_profile_outside_slab");
    }
    let floor = &rect[2][1] - depth;
    if floor <= rect[2][0] {
        return Err("transverse_profile_no_backing_material");
    }
    let mut planes: [Vec<Q>; 3] = std::array::from_fn(|k| {
        if k < 2 {
            vec![
                rect[k][0].clone(),
                footprint[k][0].clone(),
                footprint[k][1].clone(),
                rect[k][1].clone(),
            ]
        } else {
            vec![rect[k][0].clone(), floor.clone(), rect[k][1].clone()]
        }
    });
    let mut blocks = build_orthogonal_program(&OrthogonalProgram {
        base_mm: [[0, 3], [0, 3], [0, 2]],
        features: vec![BoxFeature {
            id: "removal".into(),
            operation: BoxOp::Cut,
            bounds_mm: [[1, 2], [1, 2], [1, 2]],
        }],
    })?;
    if let Some(y) = mid {
        planes[1].insert(2, y);
        let mut extra = vec![];
        for b in &mut blocks {
            let center = b.controls[0][1] == 1;
            for h in &mut b.controls {
                if h[1] >= 2 && !center {
                    h[1] += 1;
                }
            }
            if center {
                let mut upper = b.clone();
                upper.id.push_str("/upper");
                for h in &mut upper.controls {
                    h[1] += 1;
                }
                extra.push(upper);
            }
        }
        blocks.extend(extra);
    }
    for block in &mut blocks {
        block.id = format!("{id}/slab/{}", block.id);
        let h = block
            .controls
            .iter()
            .map(|old| {
                [
                    planes[0][old[0] as usize].clone(),
                    planes[1][old[1] as usize].clone(),
                    planes[2][old[2] as usize].clone(),
                    Q::one(),
                ]
            })
            .collect::<Vec<_>>();
        block.controls = crate::exact::vector::encode_homogeneous_q(&h)?;
    }
    let incidence = enumerate_faces(&blocks)?;
    let parents = blocks
        .iter()
        .map(NurbsVolume::from_bezier)
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(|_| "transverse_profile_box_encoding")?;
    let whole = |side: &BlockSide| BoundaryRegion {
        parent_id: side.block.clone(),
        axis: side.axis,
        upper: side.upper,
        domain: [[Ratio::zero(), Ratio::one()]; 2],
    };
    let interfaces = incidence
        .interfaces
        .iter()
        .map(|i| VolumeInterface {
            first: whole(&i.first),
            second: whole(&i.second),
            orientation: i.orientation,
        })
        .collect();
    let mut boundary_regions = Vec::new();
    for side in &incidence.exterior {
        let parent = parents
            .iter()
            .find(|p| p.id == side.block)
            .ok_or("transverse_profile_missing_box")?;
        let mut r = DesignBoundaryRegion {
            region: whole(side),
            feature: format!("{id}/stock"),
            lineage: object([]),
            metadata: object([]),
        };
        let k = side.axis;
        if k == 2 && on_plane(parent, &r, k, &floor) {
            r.feature = format!("feature/{id}/floor");
            r.lineage = object([
                ("operation_id", Json::String(format!("{id}-op"))),
                ("role", Json::String("pocket_floor".into())),
            ]);
        } else if k < 2 {
            for j in 0..2 {
                if on_plane(parent, &r, k, &footprint[k][j]) {
                    r.feature = format!("feature/{id}/wall");
                    r.lineage = object([
                        ("operation_id", Json::String(format!("{id}-op"))),
                        ("role", Json::String("pocket_wall".into())),
                        ("sketch_entity_id", Json::String(edges[&(k, j)].clone())),
                    ]);
                }
            }
        }
        boundary_regions.push(r);
    }
    Ok(NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: vec![],
    })
}
