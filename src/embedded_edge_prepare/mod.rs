//! Prepare extrusion-parallel sharp edges before native NURBS construction.
//! Local templates change topology during preparation; subsequent treatments
//! retain the resulting parent identities and never propagate logical splits.

mod axial;
mod extension;
mod floor_basis;
mod parents;
mod planner;
mod prism;

use crate::{constraint_system::Ratio, json::Json, nurbs_body::NurbsBody};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PreparationError {
    InvalidOperand(String),
    MissingLineage(String),
    UnsupportedPrism(String),
    Template(String),
    Assembly(String),
    Certificate(String),
    ArithmeticOverflow(String),
}
pub(crate) type Result<T> = std::result::Result<T, PreparationError>;

/// Dimensionless preparation choices, measured in the source cell/fan. They
/// are not fixture coordinates or requested treatment radii.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PreparationPolicy {
    pub single_corner_alpha: Ratio,
    pub single_corner_beta: Ratio,
    pub diamond_half_diagonal: Ratio,
    pub collar_clearance_fraction: Ratio,
}
impl Default for PreparationPolicy {
    fn default() -> Self {
        Self {
            single_corner_alpha: Ratio::new(1, 3).unwrap(),
            single_corner_beta: Ratio::new(2, 3).unwrap(),
            diamond_half_diagonal: Ratio::new(1, 4).unwrap(),
            collar_clearance_fraction: Ratio::new(1, 2).unwrap(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PreparationReport {
    pub source_parents: usize,
    pub prepared_parents: usize,
    pub prepared_edges: usize,
    pub prepared_segments: usize,
    pub single_corner_templates: usize,
    pub diamond_templates: usize,
    pub collar_templates: usize,
    /// Free collars on fans prolonged along straight boundary rays (P3).
    pub extended_collar_templates: usize,
    pub inherited_fold_pairs: usize,
    /// Extra copies of a section template in adjacent source layers, required
    /// to keep their preexisting axial traces identical before parent fusion.
    pub axial_template_copies: usize,
    /// Distinct source cells reused by those extra copies; untouched floor
    /// cells are excluded and no additional design-edge selection is created.
    pub axial_reused_source_cells: usize,
    pub extracted_spans: usize,
    pub singular_set_empty: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PreparedBody {
    pub body: NurbsBody,
    pub report: PreparationReport,
}

pub fn prepare_embedded_edges(model: &Json, policy: &PreparationPolicy) -> Result<PreparedBody> {
    let source =
        NurbsBody::from_legacy(model).map_err(|e| PreparationError::InvalidOperand(e.into()))?;
    let census =
        crate::embedded_edge_census::census(model).map_err(PreparationError::MissingLineage)?;
    let planned = planner::prepare(&source, &census, model, policy)?;
    let (parents, edges) = parents::assemble(&source, &planned)?;
    let mut body = crate::nurbs_body::assembly::assemble(&source, parents, edges)
        .map_err(|e| PreparationError::Assembly(e.into()))?;
    floor_basis::prepare_support_basis(&mut body)?;
    let mut report = planned.report;
    report.prepared_parents = body.parents.len();
    report.extracted_spans = body
        .validate_structure()
        .map_err(|e| PreparationError::Assembly(e.into()))?
        .spans;
    parents::certify(&body)?;
    Ok(PreparedBody { body, report })
}
