//! Exact removal along (-1, 0, slope) from z=0 to x=0 in a box frame.
//! The design input is one closed NURBS cycle, not a discretized tool.
mod atlas;
use super::{through_cut::validate_pocket_frame, PocketFrame};
pub use crate::exact::sweep::Proof;
use crate::{
    analysis_annulus::{self as ring, q, xy, Arc, Side},
    analysis_rails::{self as rails, Cycle, Entity},
    exact::{bezier::Q, planar::Point, spline::MAX_EXTRACTED_CELLS, sweep::Result},
    nurbs_body::NurbsBody,
};
use num_traits::Zero;

/// One box and one through removal. The cycle may have either winding.
/// The entire exit must be strictly inside the chosen adjacent face.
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

/// The proof list follows parent order and then extracted span order.
/// No field or solver is qualified by this geometry constructor.
#[derive(Debug)]
pub struct Certified {
    body: NurbsBody,
    bounds: Vec<Proof>,
}
impl Certified {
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
    corners: [Point; 4],
}

impl<'a> Strip<'a> {
    fn new(req: &'a Request<'a>) -> Result<Self> {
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
        let limit = width.clone().min(height / &req.slope);
        let mut low = limit.clone();
        let mut high = Q::zero();
        for p in cycle
            .rails
            .iter()
            .flat_map(|r| &r.charts)
            .flat_map(|c| &c.controls)
        {
            let [x, y] = xy(p);
            if x <= q(0) || x >= limit || y <= q(0) || y >= *length {
                return Err("opening hull not strictly inside adjacent-face corridor");
            }
            low = low.min(x.clone());
            high = high.max(x);
        }
        // Strictly reserve material for both end fills; a ray is never
        // followed down to zero length, even at a closed-cell vertex.
        let (a, b) = (low / q(2), (high + limit) / q(2));
        let corners = [
            [a.clone(), q(0)],
            [b.clone(), q(0)],
            [b, length.clone()],
            [a, length.clone()],
        ];
        Ok(Self {
            req,
            cycle,
            corners,
        })
    }
}

/// Compile a new static design. Rigid placement is applied after planning.
/// A failed certificate or native encoding yields no partial body.
pub fn compile(req: &Request<'_>) -> Result<Certified> {
    let strip = Strip::new(req)?;
    let count: usize = strip.cycle.rails.iter().map(|r| r.charts.len()).sum();
    let mut reason = "no certified polar correspondence for side exit";
    for splits in 2..=8 {
        if count * splits > MAX_EXTRACTED_CELLS / 4 {
            if splits == 2 {
                return Err("side exit chart budget");
            }
            break;
        }
        let arcs = ring::arcs(&strip.cycle, splits)?;
        let Ok(center) = ring::fan(&arcs, &strip.corners) else {
            continue;
        };
        for uniform in [true, false] {
            let Ok(sides) = ring::match_sides(&arcs, &strip.corners, &center, uniform) else {
                continue;
            };
            match atlas::build(&strip, &arcs, &sides) {
                Ok(result) => return Ok(result),
                Err(e) => reason = e,
            }
        }
    }
    Err(reason)
}
