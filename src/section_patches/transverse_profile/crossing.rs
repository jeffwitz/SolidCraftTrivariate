//! Assemble a stock-aligned rectangular cut across the diameter of a circular
//! blind pocket. The active intervals of both cuts determine cell occupancy.
use super::{crossing_geometry as charts, *};
use crate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    edge_ops::EdgeOperation,
    exact::vector::cross3_q,
    incidence::{enumerate_faces, BlockSide},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    section_patches::{BlindPocketRequest, PocketEntry},
};
use std::collections::BTreeMap;

struct Cut {
    stock: Bounds,     // The canonical origin lies on the axis of the old pocket.
    side: [[Q; 2]; 2], // Cutter's y and z bounds in that frame.
    edge: BTreeMap<(usize, usize), String>,
    floor: Q,
    radius: Q,
    fillet: Q,
    contour: String,
}
struct Tagged {
    block: BracketBlock,
    ring: bool,
    lip: bool,
}
impl Cut {
    fn blocks(&self) -> Result<Vec<Tagged>> {
        let c = [Q::zero(), Q::zero()];
        let plan = charts::plan(
            &c,
            &self.radius,
            &[self.stock[0].clone(), self.stock[1].clone()],
            &self.side[0],
        )?;
        let roof = &self.stock[2][1];
        let lip_start = roof - &self.fillet;
        let mut z = vec![
            self.stock[2][0].clone(),
            self.side[1][0].clone(),
            self.floor.clone(),
            self.side[1][1].clone(),
            lip_start.clone(),
            roof.clone(),
        ];
        z.dedup();
        if !z.windows(2).all(|p| p[0] < p[1]) {
            return Err("crossing_invalid_axial_cut_order");
        }
        let mut out = vec![];
        for (j, p) in z.windows(2).enumerate() {
            let height = [p[0].clone(), p[1].clone()];
            let cut = p[0] >= self.side[1][0] && p[1] <= self.side[1][1];
            let lip = p[0] == lip_start;
            for (k, s) in plan.outer.iter().enumerate() {
                if cut && s.cut {
                    continue;
                }
                let id = format!("{}/corona/{k}/{j}", self.contour);
                out.push(Tagged {
                    block: charts::ring(id, s, &c, &self.radius, &height, lip)?,
                    ring: true,
                    lip,
                });
            }
            if p[1] <= self.floor {
                for (k, s) in plan.core.iter().enumerate() {
                    if cut && s.cut {
                        continue;
                    }
                    let id = format!("{}/disk/{k}/{j}", self.contour);
                    out.push(Tagged {
                        block: charts::extrude(id, s, &height)?,
                        ring: false,
                        lip: false,
                    });
                }
            }
        }
        Ok(out)
    }
    /// Classify each exterior face from its explicit construction, clipping
    /// planes and original design definitions. An unexplained face is fatal.
    fn body(
        &self,
        before: &NurbsBody,
        stock: &NurbsBody,
        req: &BlindPocketRequest,
    ) -> Result<NurbsBody> {
        let tagged = self.blocks()?;
        let tag = tagged
            .iter()
            .map(|t| (t.block.id.clone(), (t.ring, t.lip)))
            .collect::<BTreeMap<_, _>>();
        let blocks = tagged.into_iter().map(|t| t.block).collect::<Vec<_>>();
        let topology = enumerate_faces(&blocks)?;
        if !topology.collapsed.is_empty() {
            return Err("crossing_unexpected_collapsed_face");
        }
        let parents = blocks
            .iter()
            .map(|p| NurbsVolume::from_bezier(p).map_err(|_| "crossing_parent_storage"))
            .collect::<Result<Vec<_>>>()?;
        let index = parents
            .iter()
            .map(|p| (p.id.as_str(), p))
            .collect::<BTreeMap<_, _>>();
        let mut boundary_regions = vec![];
        let region = |s: &BlockSide| BoundaryRegion {
            parent_id: s.block.clone(),
            axis: s.axis,
            upper: s.upper,
            domain: [[Ratio::zero(), Ratio::one()]; 2],
        };
        for s in &topology.exterior {
            let p = index[s.block.as_str()];
            let (ring, lip) = tag[&s.block];
            let mut r = DesignBoundaryRegion {
                region: region(s),
                feature: String::new(),
                lineage: object([]),
                metadata: object([]),
            };
            let stock_face = self.stock.iter().enumerate().find_map(|(k, bs)| {
                bs.iter().find(|v| on_plane(p, &r, k, v)).and_then(|v| {
                    stock
                        .boundary_regions
                        .iter()
                        .find(|old| on_plane(&stock.parents[0], old, k, v))
                })
            });
            let role = if ring && s.axis == 1 && !s.upper {
                Some(if lip { "cap_fillet" } else { "blind_wall" })
            } else if !ring && s.axis == 2 && s.upper && on_plane(p, &r, 2, &self.floor) {
                Some("blind_floor")
            } else {
                None
            };
            if let Some(old) = stock_face {
                r.feature = old.feature.clone();
                r.lineage = old.lineage.clone();
            } else if let Some(role) = role {
                let old = before
                    .boundary_regions
                    .iter()
                    .find(|old| {
                        old.lineage.field("role").and_then(Json::text) == Ok(role)
                            && old.lineage.field("operation_id").and_then(Json::text)
                                == Ok(&req.pocket.operation_id)
                    })
                    .ok_or("crossing_prior_face_lineage_missing")?;
                r.feature = old.feature.clone();
                r.lineage = old.lineage.clone();
                r.metadata = old.metadata.clone();
            } else if on_plane(p, &r, 0, &Q::zero()) {
                r.feature = format!("feature/{}/floor", self.contour);
                r.lineage = object([
                    ("operation_id", Json::String(format!("{}-op", self.contour))),
                    ("role", Json::String("pocket_floor".into())),
                ]);
            } else if let Some((_, entity)) = self
                .edge
                .iter()
                .find(|((k, j), _)| on_plane(p, &r, 1 + *k, &self.side[*k][*j]))
            {
                r.feature = format!("feature/{}/wall", self.contour);
                r.lineage = object([
                    ("operation_id", Json::String(format!("{}-op", self.contour))),
                    ("role", Json::String("pocket_wall".into())),
                    ("sketch_entity_id", Json::String(entity.clone())),
                ]);
            } else {
                return Err("crossing_unexplained_exterior_face");
            }
            boundary_regions.push(r);
        }
        let interfaces = topology
            .interfaces
            .iter()
            .map(|i| VolumeInterface {
                first: region(&i.first),
                second: region(&i.second),
                orientation: i.orientation,
            })
            .collect();
        let body = NurbsBody {
            parents,
            interfaces,
            boundary_regions,
            embedded_edges: vec![],
        };
        body.validate_structure()?;
        body.validate_interface_orientation()?;
        Ok(body)
    }
}
pub(super) fn build(
    before: &NurbsBody,
    stock_world: &NurbsBody,
    prior: &[NativeOperation],
    contour: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
) -> Result<NurbsBody> {
    let [NativeOperation::BlindPocket { request }, suffix @ ..] = prior else {
        return Err("crossing_requires_single_prior_pocket");
    };
    if request.pocket.entry != PocketEntry::Upper || !before.embedded_edges.is_empty() {
        return Err("crossing_prior_history_unsupported");
    }
    let fillet = match suffix {
        [] => Q::zero(),
        [op] => match op.cap() {
            Some((s, EdgeOperation::Fillet { radius_mm }))
                if s.upper
                    && s.wall_feature == format!("feature/{}/wall", request.pocket.contour) =>
            {
                Q::new(radius_mm.numerator.into(), radius_mm.denominator.into())
            }
            _ => return Err("crossing_prior_treatment_unsupported"),
        },
        _ => return Err("crossing_prior_history_unsupported"),
    };
    let ex = frame.normal.clone().map(|x| -x);
    let ez = request.frame.normal.clone();
    let ey = cross3_q(&ez, &ex);
    let origin = std::array::from_fn(|k| {
        &request.frame.origin[k]
            + &request.frame.x_axis[k] * &request.pocket.centre[0]
            + &request.frame.y_axis[k] * &request.pocket.centre[1]
    });
    let axes = PocketFrame {
        origin,
        x_axis: ex,
        y_axis: ey,
        normal: ez,
    };
    super::super::through_cut::validate_pocket_frame(&axes)?;
    let stock = local(stock_world, &axes)?;
    let [base] = stock.parents.as_slice() else {
        return Err("crossing_requires_rectangular_stock");
    };
    let bounds: Bounds =
        std::array::from_fn(|k| limits(base.controls.iter().map(|h| coord(h, k))).unwrap());
    if &bounds[0][0] + depth != Q::zero() {
        return Err("crossing_rectangle_must_reach_pocket_diameter");
    }
    let ranges = [profile_bounds(profile, 0)?, profile_bounds(profile, 1)?];
    let edges = super::cartesian::rectangle(profile, &ranges)?;
    let mut side = vec![];
    let mut edge = BTreeMap::new();
    for (i, d) in [&axes.y_axis, &axes.normal].into_iter().enumerate() {
        let candidate = [dot3_q(d, &frame.x_axis), dot3_q(d, &frame.y_axis)];
        let k = candidate
            .iter()
            .position(|v| v.abs().is_one())
            .ok_or("crossing_sketch_axes_must_align")?;
        let offset = dot3_q(
            d,
            &std::array::from_fn(|j| &frame.origin[j] - &axes.origin[j]),
        );
        let limits = ranges[k].clone().map(|x| &offset + &candidate[k] * x);
        let forward = limits[0] < limits[1];
        for j in 0..2 {
            edge.insert((i, j), edges[&(k, if forward { j } else { 1 - j })].clone());
        }
        side.push(if forward {
            limits
        } else {
            [limits[1].clone(), limits[0].clone()]
        });
    }
    let side: [[Q; 2]; 2] = side.try_into().unwrap();
    let floor = &bounds[2][1] - &request.pocket.depth;
    if !(bounds[2][0] < side[1][0]
        && side[1][0] < floor
        && floor < side[1][1]
        && side[1][1] < &bounds[2][1] - &fillet)
    {
        return Err("crossing_rectangle_must_intersect_wall_and_floor");
    }
    for interval in &bounds[..2] {
        if interval[0] >= -(&request.pocket.radius + &fillet)
            || interval[1] <= &request.pocket.radius + &fillet
        {
            return Err("crossing_prior_pocket_outside_stock");
        }
    }
    let mut history = NativeHistory::new(stock_world.clone())?;
    for op in prior {
        history.push_operation(op.clone(), None)?;
    }
    if history.body() != before {
        return Err("crossing_prior_body_history_mismatch");
    }
    let cut = Cut {
        stock: bounds,
        side,
        edge,
        floor,
        radius: request.pocket.radius.clone(),
        fillet,
        contour: contour.to_string(),
    };
    let mut out = cut.body(before, &stock, request)?;
    world(&mut out, &axes)?;
    Ok(out)
}
