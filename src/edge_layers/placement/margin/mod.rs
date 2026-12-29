//! A local sheet around a verified free margin. The rest of the boundary
//! may have curved, non-rational normals. Only material in the margin
//! moves, and the original longitudinal parameters are retained.
use super::*;
use crate::{
    exact::{polynomial as poly, spline_tensor},
    incidence::Orientation,
    nurbs_body::DesignBoundaryRegion,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::{stored_ratio, uniform_bezier_knots, WideNurbsVolume as Parent},
    tolerance::{APPROX, COLUMN_RELATIVE},
};

mod chart;
mod collar;
mod registry;
mod support_check;
mod transport;
pub(crate) use support_check::allowance;

pub(crate) struct Cylinder {
    pub center: Point3,
    pub axis: Point3,
    pub radius: Q,
}

struct Job {
    front: bool,
    entry: String,
    wall: String,
    motion: Motion,
}
enum Motion {
    Slide(bool),
    Radial { center: Point3, radius: Q },
}
// The side component distinguishes two parallel rails on one plane.
// A closed circular entry reserves both sides.
type Slot = (usize, bool, Option<bool>);
struct Grid {
    frame: [Point3; 3],
    limits: [[Q; 2]; 3],
    jobs: Map<Slot, Job>,
    guards: Map<(usize, bool), bool>,
    d: Q,
    reach: Q,
}
struct Chart {
    // All columns in a row have the same longitudinal clock.
    rows: [Vec<Vec<Q>>; 3],
}
#[derive(Clone, Copy)]
struct Strip {
    parent: usize,
    depth: usize,
    upper: bool,
    region: usize,
    slot: Slot,
}

fn inward(upper: bool) -> Q {
    if upper {
        -Q::one()
    } else {
        Q::one()
    }
}
fn unit() -> [Ratio; 2] {
    [Ratio::zero(), Ratio::one()]
}
fn parameter(q: Q) -> Result<Ratio> {
    stored_ratio(q).map_err(|_| "margin parameter is too large")
}
/// Preserve ordinary parallel prisms and their previous tiling. Use a
/// free margin first when a tensor direction has parallel fibres of
/// unequal depths, or for a shared piecewise-polynomial sweep clock.
pub(crate) fn applicable(source: &WideNurbsBody) -> bool {
    synchronized(source) || source.parents.iter().any(transport::varying_depth)
}

fn synchronized(source: &WideNurbsBody) -> bool {
    source.parents.iter().any(|p| p.shape[0] > p.degrees[0] + 1)
        && source.parents.iter().all(|p| {
            p.shape[1..] == [2, 2]
                && !p.controls.is_empty()
                && p.controls.iter().all(|h| h[3] == p.controls[0][3])
        })
}

pub(crate) fn place(
    source: &WideNurbsBody,
    picks: &[Seed],
    kind: Finish,
    size: Ratio,
    budget: usize,
) -> std::result::Result<FittedView, String> {
    if source.parents.len() > budget
        || !source.embedded_edges.is_empty()
        || picks.is_empty()
        || size.numerator() <= 0
    {
        return Err("unsupported margin operand".into());
    }
    source.validate_structure()?;
    source.validate_interface_orientation()?;
    let mut fitted = if synchronized(source) {
        swept(source, picks, kind, size, budget)?
    } else {
        transport::project(source, picks, kind, rational(size), budget)?
    };
    fitted.body.validate_interface_orientation()?;
    fitted.body.validate_structure()?;
    fitted.singular_vertices = crate::section_patches::certify_vertex_spans(&fitted.body)?;
    if !fitted.singular_vertices.is_empty() {
        return Err("singular margin".into());
    }
    Ok(fitted)
}

fn swept(
    source: &WideNurbsBody,
    picks: &[Seed],
    kind: Finish,
    size: Ratio,
    budget: usize,
) -> std::result::Result<FittedView, String> {
    let (mut grid, mut charts) = Grid::read(&source.parents, rational(size))?;
    for seed in picks {
        grid.resolve(seed)?;
    }
    let strips = grid.supports(source, &charts)?;
    if source.parents.len() + strips.len() > budget {
        return Err("margin cell budget".into());
    }
    grid.limit_reach(&charts)?;
    for chart in &mut charts {
        grid.stations(chart)?;
    }
    Ok(registry::assemble(source, &grid, &charts, &strips, kind)?)
}
