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
struct Grid {
    frame: [Point3; 3],
    limits: [[Q; 2]; 3],
    jobs: Map<usize, Job>,
    guards: Map<usize, bool>,
    d: Q,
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
/// Only polynomial sections in a common sweep frame need this option.
/// An ordinary single-span box or circular-prism fit is kept unchanged.
pub(crate) fn applicable(source: &WideNurbsBody) -> bool {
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
    if !applicable(source)
        || source.parents.len() > budget
        || !source.embedded_edges.is_empty()
        || picks.is_empty()
        || size.numerator() <= 0
    {
        return Err("unsupported margin operand".into());
    }
    source.validate_structure()?;
    source.validate_interface_orientation()?;
    let (mut grid, mut charts) = Grid::read(&source.parents, rational(size))?;
    for seed in picks {
        grid.resolve(seed)?;
    }
    let strips = grid.supports(source, &charts)?;
    if source.parents.len() + strips.len() > budget {
        return Err("margin cell budget".into());
    }
    for chart in &mut charts {
        grid.stations(chart)?;
    }
    let mut fitted = registry::assemble(source, &grid, &charts, &strips, kind)?;
    fitted.body.validate_interface_orientation()?;
    fitted.body.validate_structure()?;
    fitted.singular_vertices = crate::section_patches::certify_vertex_spans(&fitted.body)?;
    if !fitted.singular_vertices.is_empty() {
        return Err("singular margin".into());
    }
    Ok(fitted)
}
