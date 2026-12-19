//! Exact rail-attached working partition of regular aligned native cells.
use super::*;
use crate::{bracket::BracketBlock, incidence::BlockSide};
mod sheets;
mod split;

pub type Bounds = [[Q; 2]; 3];

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Child {
    pub source: usize,
    /// Affine preimage in the original tensor chart (all three coordinates).
    pub bounds: Bounds,
    /// (source rail, span) pairs running along an actual edge of the child.
    pub ribbons: Vec<(usize, usize)>,
}

pub struct Layers {
    pub wall_names: Vec<String>,
    pub children: Vec<Child>,
    /// Exterior working side to original design identity index.
    pub boundary: BTreeMap<Side, usize>,
    /// Parent contact for every fragment, None for inserted simple knots.
    pub face_sources: Vec<Option<usize>>,
    /// The plan on the original mesh, together with the rows its rails index.
    pub source: NativeExtraction,
    pub spline: Spline,
    pub sheets: Vec<Sheet>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sheet {
    pub axis: usize,
    pub parents: Vec<usize>,
    /// Distinct incident sector requests from the low and high ends.
    pub ends: [usize; 2],
    /// Internal parameter values only. One midpoint for merged opposition.
    pub cuts: Vec<Q>,
}

/// The requested parametric band width is a minimum, at most half a cell.
/// The budget counts child volumes including all conformity propagation.
pub fn build(
    blocks: &[BracketBlock],
    design: &[(BlockSide, String)],
    width: &Q,
    budget: usize,
) -> Result<Layers> {
    if width <= &Q::zero() || width + width > Q::one() {
        return Err("rail_width");
    }
    let (mesh, labels, wall_names) = native::prepare_native(blocks, design, budget)?;
    let (plan, spline) = mesh.extract_wall_first(&labels)?;
    if plan.rails.is_empty() {
        return Err("rail_no_seam");
    }
    let source = NativeExtraction {
        wall_names: wall_names.clone(),
        plan,
        spline,
    };
    let requests = sheets::requests(&mesh, &source.plan)?;
    let sheets = sheets::select(&mesh, &requests, width, budget)?;
    let partition = split::partition(&mesh, &labels, &source.spline, &sheets, &requests)?;
    let spline = compatible::prescribed(partition.mesh, &partition.orders)?;
    Ok(Layers {
        wall_names,
        source,
        spline,
        sheets,
        children: partition.children,
        boundary: partition.boundary,
        face_sources: partition.parents,
    })
}
