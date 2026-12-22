//! Parallel removal along a planar or spatial direction to the first box boundary.
//! The design input is one closed NURBS cycle, not a discretized tool.
mod atlas;
mod crossing;
mod spatial;
use super::{through_cut::validate_pocket_frame, PocketFrame};
pub use crate::exact::sweep::Proof;
use crate::{
    analysis_annulus::{self as ring, q, xy, Arc, Side},
    analysis_rails::{self as rails, Cycle, Entity},
    exact::{bezier::Q, planar::Point, spline::MAX_EXTRACTED_CELLS, sweep::Result},
    nurbs_body::NurbsBody,
};
use num_traits::Zero;
pub use spatial::{compile_spatial, SpatialRequest};

/// One box and one through removal. The cycle may have either winding.
/// The exit is derived, never supplied. `compile` requires side-only.
pub struct Request<'a> {
    pub stock: &'a str,
    pub removal: &'a str,
    /// From the shared edge: x into the entry face, y along the edge,
    /// normal into the stock. Coordinates are exact millimetres.
    pub frame: &'a PocketFrame,
    /// Dimensions in (entry x, common edge, inward normal) order.
    pub size: [Q; 3],
    /// Positive inward depth per unit of travel towards the side.
    pub slope: Q,
    /// Ordered, exactly joined sketch entities in entry coordinates.
    pub contour: &'a [Entity<'a>],
}

/// Derived from the first boundary hit by the opening, not a planner option.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Exit {
    Side,
    AcrossEdge,
    AcrossVertex,
    Opposite,
}

/// The proof list follows parent order and then extracted span order.
/// No field or solver is qualified by this geometry constructor.
#[derive(Debug)]
pub struct Certified {
    body: NurbsBody,
    bounds: Vec<Proof>,
    exit: Exit,
    deviation: Q,
}
impl Certified {
    pub fn exit(&self) -> Exit {
        self.exit
    }
    /// Certified upper bound on the distance in mm to the ideal clipped wall, including the
    /// entry and all exit traces. Zero means exact on the quantized input.
    pub fn deviation(&self) -> &Q {
        &self.deviation
    }

    pub fn body(&self) -> &NurbsBody {
        &self.body
    }
    pub fn bounds(&self) -> &[Proof] {
        &self.bounds
    }
}

struct Strip<'a> {
    req: &'a Request<'a>,
    cycle: Cycle,
    limit: Q,
    exit: Exit,
    deviation: Q,
    corners: [Point; 4],
}

impl<'a> Strip<'a> {
    fn new(req: &'a Request<'a>, side_only: bool) -> Result<Self> {
        validate_pocket_frame(req.frame)?;
        if req.stock.trim().is_empty()
            || req.stock == req.removal
            || req.size.iter().any(|d| d <= &q(0))
            || req.slope <= q(0)
        {
            return Err("invalid side exit stock or direction");
        }
        if req.contour.len() > MAX_EXTRACTED_CELLS / 8 {
            return Err("side exit chart budget");
        }
        let cycle = rails::plan(req.removal, req.contour, &q(4), 32)?;
        let [width, length, height] = &req.size;
        let limit = height / &req.slope;
        let mut low = width.clone();
        let mut high = Q::zero();
        for p in cycle
            .rails
            .iter()
            .flat_map(|r| &r.charts)
            .flat_map(|c| &c.controls)
        {
            let [x, y] = xy(p);
            if x <= q(0) || x >= *width || (side_only && x >= limit) || y <= q(0) || y >= *length {
                return Err("opening hull not strictly inside adjacent-face corridor");
            }
            low = low.min(x.clone());
            high = high.max(x);
        }
        // Strictly reserve material for both end fills; a ray is never
        // followed down to zero length, even at a closed-cell vertex.
        let (exit, left, right) = if high < limit {
            (Exit::Side, q(0), limit.clone().min(width.clone()))
        } else if low > limit {
            (Exit::Opposite, limit.clone(), width.clone())
        } else if low < limit && limit < high {
            (Exit::AcrossEdge, q(0), width.clone())
        } else {
            return Err("non-transverse box edge contact");
        };
        let (a, b) = ((left + low) / q(2), (high + right) / q(2));
        let corners = [
            [a.clone(), q(0)],
            [b.clone(), q(0)],
            [b, length.clone()],
            [a, length.clone()],
        ];
        Ok(Self {
            req,
            cycle,
            limit,
            exit,
            deviation: Q::zero(),
            corners,
        })
    }
}

/// Require a side-only exit. Rigid placement is applied after planning.
/// A failed certificate or native encoding yields no partial body.
pub fn compile(req: &Request<'_>) -> Result<Certified> {
    plan(Strip::new(req, true)?)
}

/// First-hit construction. No requested face, contour cuts or mesh input.
/// Unlike `compile`, a transverse edge crossing and an opposite-only exit
/// are permitted. Check `deviation()` before treating a result as exact.
pub fn compile_oblique(req: &Request<'_>) -> Result<Certified> {
    plan(Strip::new(req, false)?)
}

fn plan(mut strip: Strip<'_>) -> Result<Certified> {
    let count: usize = strip.cycle.rails.iter().map(|r| r.charts.len()).sum();
    if count > MAX_EXTRACTED_CELLS / 8 {
        return Err("side exit chart budget");
    }
    let edge = if strip.exit == Exit::AcrossEdge {
        Some(crossing::partition(&mut strip)?)
    } else {
        None
    };
    let mut reason = "no certified polar correspondence for side exit";
    for splits in 2..=8 {
        if count * splits > MAX_EXTRACTED_CELLS / 4 {
            if splits == 2 {
                return Err("side exit chart budget");
            }
            break;
        }
        let (arcs, center) = if let Some((pieces, center)) = &edge {
            let arcs = crossing::subdivide(pieces, splits)?;
            if ring::verify_fan(&arcs, &strip.corners, center).is_err() {
                continue;
            }
            (arcs, center.clone())
        } else {
            let arcs = ring::arcs(&strip.cycle, splits)?;
            let Ok(center) = ring::fan(&arcs, &strip.corners) else {
                continue;
            };
            (arcs, center)
        };
        for uniform in [true, false] {
            let Ok(sides) = crossing::correspondence(&strip, &arcs, &center, uniform) else {
                continue;
            };
            let layers: &[usize] = if strip.exit == Exit::Side {
                &[2]
            } else {
                &[2, 4, 8, 16]
            };
            for &n in layers {
                if arcs.len() * 2 * n > MAX_EXTRACTED_CELLS {
                    break;
                }
                match atlas::build(&strip, &arcs, &sides, n) {
                    Ok(result) => return Ok(result),
                    Err(e) => {
                        reason = e;
                        if e != crate::exact::sweep::OBLIQUE_QUALITY {
                            break;
                        }
                    }
                }
            }
        }
    }
    Err(reason)
}
