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

mod compact;

struct Partition {
    tagged: Vec<Tagged>,
    exterior: Vec<BoundaryRegion>,
    interfaces: Vec<VolumeInterface>,
}

fn whole(side: &BlockSide) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: side.block.clone(),
        axis: side.axis,
        upper: side.upper,
        domain: [[Ratio::zero(), Ratio::one()]; 2],
    }
}

struct Cut {
    stock: Bounds,     // The canonical origin lies on the axis of the old pocket.
    side: [[Q; 2]; 2], // Cutter's y and z bounds in that frame.
    edge: BTreeMap<(usize, usize), String>,
    floor: Q,
    radius: Q,
    setback: Q,
    rim: charts::Rim,
    contour: String,
    collar: Option<Q>,
}
struct Tagged {
    block: BracketBlock,
    ring: bool,
    lip: bool,
}
/// A straight interpolation from an exact wall anchor to its shared cylindrical
/// event. The endpoint y displacement bounds the whole connector as its
/// affine weight increases from 0 to 1. Check all homogeneous controls on
/// the plane and both ends of the segment, so no unrelated wall is selected.
fn shared_wall(p: &NurbsVolume, side: &BlockSide, anchor: &[Q; 2], event: &[Q; 2]) -> bool {
    let dx = &event[0] - &anchor[0];
    let dy = &event[1] - &anchor[1];
    if dx.is_zero() {
        return false;
    }
    let tip = if side.upper {
        p.shape[side.axis] - 1
    } else {
        0
    };
    let (mut first, mut last) = (false, false);
    for (i, h) in p.controls.iter().enumerate() {
        let local = [
            i / (p.shape[1] * p.shape[2]),
            i / p.shape[2] % p.shape[1],
            i % p.shape[2],
        ];
        if local[side.axis] != tip {
            continue;
        }
        let x = coord(h, 0) - &anchor[0];
        let y = coord(h, 1) - &anchor[1];
        if &dx * &y != &dy * &x || h[3] <= 0 {
            return false;
        }
        let t = x / &dx;
        if t.is_negative() || t > Q::one() {
            return false;
        }
        first |= t.is_zero();
        last |= t.is_one();
    }
    first && last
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
        let lip_start = roof - &self.setback;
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
                    block: charts::ring(
                        id,
                        s,
                        &c,
                        &self.radius,
                        &height,
                        if lip { self.rim } else { charts::Rim::Straight },
                    )?,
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
    fn layered(&self) -> Result<Partition> {
        let tagged = self.blocks()?;
        let blocks: Vec<_> = tagged.iter().map(|t| t.block.clone()).collect();
        let topology = enumerate_faces(&blocks)?;
        if !topology.collapsed.is_empty() {
            return Err("crossing_unexpected_collapsed_face");
        }
        let interfaces = topology
            .interfaces
            .iter()
            .map(|i| VolumeInterface {
                first: whole(&i.first),
                second: whole(&i.second),
                orientation: i.orientation,
            })
            .collect();
        Ok(Partition {
            tagged,
            interfaces,
            exterior: topology.exterior.iter().map(whole).collect(),
        })
    }

    /// Keep a single lineage classifier for both the historical layered
    /// partition and the locally maximal axial charts.
    fn body(
        &self,
        before: &NurbsBody,
        stock: &NurbsBody,
        req: &BlindPocketRequest,
        compact: bool,
    ) -> Result<NurbsBody> {
        let Partition {
            tagged,
            exterior,
            interfaces,
        } = if compact {
            self.compact()?
        } else {
            self.layered()?
        };
        let tag = tagged
            .iter()
            .map(|t| (t.block.id.as_str(), (t.ring, t.lip)))
            .collect::<BTreeMap<_, _>>();
        let parents = tagged
            .iter()
            .map(|t| NurbsVolume::from_bezier(&t.block).map_err(|_| "crossing_parent_storage"))
            .collect::<Result<Vec<_>>>()?;
        let index = parents
            .iter()
            .map(|p| (p.id.as_str(), p))
            .collect::<BTreeMap<_, _>>();
        let contacts = super::super::left_circle_contacts(
            &[Q::zero(), Q::zero()],
            &self.radius,
            &self.side[0],
        )?;
        let mut boundary_regions = vec![];
        for region in exterior {
            let s = BlockSide {
                block: region.parent_id.clone(),
                axis: region.axis,
                upper: region.upper,
            };
            let p = index[region.parent_id.as_str()];
            let (ring, lip) = tag[region.parent_id.as_str()];
            let mut r = DesignBoundaryRegion {
                region,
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
                Some(if !lip {
                    "blind_wall"
                } else if self.rim == charts::Rim::Chamfer {
                    "cap_chamfer"
                } else {
                    "cap_fillet"
                })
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
            } else if let Some(((axis, index), entity)) = self.edge.iter().find(|((k, j), _)| {
                on_plane(p, &r, 1 + *k, &self.side[*k][*j])
                    || (*k == 0
                        && !contacts[*j].error_mm.is_zero()
                        && [self.stock[0][0].clone(), Q::zero()].into_iter().any(|x| {
                            let anchor = [x, self.side[0][*j].clone()];
                            {
                                let event = &contacts[*j].point;
                                let mid = self.inset(&anchor, &contacts);
                                shared_wall(p, &s, &anchor, event)
                                    || (self.collar.is_some()
                                        && (shared_wall(p, &s, &anchor, &mid)
                                            || shared_wall(p, &s, &mid, event)))
                            }
                        }))
            }) {
                r.feature = format!("feature/{}/wall", self.contour);
                r.lineage = object([
                    ("operation_id", Json::String(format!("{}-op", self.contour))),
                    ("role", Json::String("pocket_wall".into())),
                    ("sketch_entity_id", Json::String(entity.clone())),
                ]);
                if *axis == 0 && !contacts[*index].error_mm.is_zero() {
                    r.metadata = object([
                        (
                            "construction",
                            Json::String("shared_rational_circular_contact".into()),
                        ),
                        (
                            "trim_error_upper_mm",
                            Json::String(contacts[*index].error_mm.to_string()),
                        ),
                    ]);
                }
            } else {
                return Err("crossing_unexplained_exterior_face");
            }
            boundary_regions.push(r);
        }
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
    compact: bool,
    local_band: bool,
) -> Result<NurbsBody> {
    construct(
        before,
        stock_world,
        prior,
        contour,
        frame,
        depth,
        profile,
        compact,
        local_band,
        None,
    )
}

pub(in crate::section_patches) fn isolate(
    state: &NurbsBody,
    section: &SectionHistory,
    previous: &[NativeOperation],
    width: Q,
) -> Result<NurbsBody> {
    let [prior @ .., NativeOperation::TransverseProfile { request: p }] = previous else {
        return Err("native_cap_no_plain_span");
    };
    let stock = section.body()?;
    construct(
        state,
        &stock,
        prior,
        &p.contour,
        &p.frame,
        &p.depth,
        &p.profile,
        true,
        false,
        Some(width),
    )
}

#[allow(clippy::too_many_arguments)]
fn construct(
    before: &NurbsBody,
    stock_world: &NurbsBody,
    prior: &[NativeOperation],
    contour: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
    compact: bool,
    local_band: bool,
    collar: Option<Q>,
) -> Result<NurbsBody> {
    let [NativeOperation::BlindPocket { request }, suffix @ ..] = prior else {
        return Err("crossing_requires_single_prior_pocket");
    };
    if request.pocket.entry != PocketEntry::Upper || !before.embedded_edges.is_empty() {
        return Err("crossing_prior_history_unsupported");
    }
    let (rim, setback) = match suffix {
        [] => (charts::Rim::Straight, Q::zero()),
        [op] => {
            let (selection, treatment) = op.cap().ok_or("crossing_prior_treatment_unsupported")?;
            if !selection.upper
                || selection.wall_feature != format!("feature/{}/wall", request.pocket.contour)
            {
                return Err("crossing_prior_treatment_unsupported");
            }
            let (rim, size) = match treatment {
                EdgeOperation::Fillet { radius_mm } => (charts::Rim::Fillet, radius_mm),
                EdgeOperation::Chamfer {
                    setback_first_mm: a,
                    setback_second_mm: b,
                } if a == b => (charts::Rim::Chamfer, a),
                _ => return Err("crossing_prior_treatment_unsupported"),
            };
            (rim, Q::new(size.numerator.into(), size.denominator.into()))
        }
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
        && side[1][1] < &bounds[2][1] - &setback)
    {
        return Err("crossing_rectangle_must_intersect_wall_and_floor");
    }
    for interval in &bounds[..2] {
        if interval[0] >= -(&request.pocket.radius + &setback)
            || interval[1] <= &request.pocket.radius + &setback
        {
            return Err("crossing_prior_pocket_outside_stock");
        }
    }
    let mut history = NativeHistory::new(stock_world.clone())?;
    for op in prior {
        history.push_operation(op.clone(), None)?;
    }
    if collar.is_none() && history.body() != before {
        return Err("crossing_prior_body_history_mismatch");
    }
    let mut cut = Cut {
        stock: bounds,
        side,
        edge,
        floor,
        radius: request.pocket.radius.clone(),
        rim,
        setback,
        contour: contour.to_string(),
        collar: None,
    };
    // A cap edit supplies the already crossed operand. Verify it against
    // the same replayed prefix that supplies the banded construction.
    if let Some(width) = collar {
        let mut original = cut.body(history.body(), &stock, request, compact)?;
        world(&mut original, &axes)?;
        if original != *before {
            return Err("crossing_support_history_mismatch");
        }
        cut.collar = Some(width);
    }
    if local_band && cut.setback.is_positive() {
        let clearance = cut.stock[..2]
            .iter()
            .flat_map(|[lo, hi]| [-lo, hi.clone()])
            .min()
            .ok_or("crossing_collar_clearance")?
            - &cut.radius
            - &cut.setback;
        let width = cut
            .radius
            .clone()
            .min(clearance / Q::from_integer(2.into()));
        if !width.is_positive() {
            return Err("crossing_collar_clearance");
        }
        cut.collar = Some(width);
    }
    let mut out = cut.body(history.body(), &stock, request, compact)?;
    world(&mut out, &axes)?;
    Ok(out)
}
