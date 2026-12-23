//! Frozen automatic choices for dimensional edits. These
//! are neither authored constraints nor a new saved-body format.
use super::*;
pub(crate) mod policy;

/// The winning arrangement including split contours and exact cut endpoints,
/// not a generation index. A score or a body cannot manufacture this token.
#[derive(Clone, Debug)]
pub struct Realization {
    sketch: Sketch,
    layout: ArrangementInput,
    source: Proposal,
    level: Level,
    pub(super) grids: Vec<quality::ParentGrid>,
    pub(super) axial: usize,
    pub(super) charts: Vec<chart::Factorization>,
}

#[derive(Debug, PartialEq, Eq)]
pub enum EditError {
    Intake(String),
    ChangedSection,
    StaleBody,
    Proof(Reject),
    Correspondence,
}

impl Realization {
    pub(super) fn capture(
        sketch: &Sketch,
        layout: ArrangementInput,
        source: Proposal,
        report: &Report,
        charts: Vec<chart::Factorization>,
    ) -> Self {
        Self {
            sketch: sketch.clone(),
            layout,
            source,
            level: report.level,
            grids: report.grids.clone(),
            axial: report.axial,
            charts,
        }
    }

    pub fn source(&self) -> Proposal {
        self.source
    }

    pub(crate) fn replay(&self, recipe: &Json) -> Result<RefinedSection, EditError> {
        let intake = |s: &'static str| EditError::Intake(s.into());
        let world = curved_skeleton::separated_section(recipe).map_err(intake)?;
        let (sketch, basis) = frame::normalized(&world).map_err(intake)?;
        // Includes operation and recipe identifiers, ordered oriented walls,
        // their exact controls and any source metadata. Height is normalized.
        if sketch != self.sketch {
            return Err(EditError::ChangedSection);
        }
        let (_, reverse) = sections(&sketch).map_err(EditError::Intake)?;
        let job = curved_skeleton::support_job(&sketch).map_err(intake)?;
        let mut context = Search::new(
            &world,
            &sketch,
            basis,
            &reverse,
            sketch_corner_supports::supports(&job),
        );
        let (mut coarse, mut final_body, _) = context
            .evaluate(&self.layout, Some(self))
            .map_err(EditError::Proof)?;
        context
            .restore(&mut coarse, &mut final_body)
            .map_err(|e| EditError::Proof(Reject::Map(e)))?;
        let report = &final_body.report;
        if report.level != self.level || report.axial != self.axial || report.grids != self.grids {
            return Err(EditError::Correspondence);
        }
        Ok(final_body)
    }

    /// Height and positive planar similarities only. Require the exact
    /// compiled revision, including boundary ownership and interface maps.
    /// A failed proof never invokes a proposal generator or grid search.
    pub fn edit(
        &self,
        previous: &Json,
        current: &NurbsBody,
        edited: &Json,
    ) -> Result<RefinedSection, EditError> {
        if self.replay(previous)?.body != *current {
            return Err(EditError::StaleBody);
        }
        let next = self.replay(edited)?;
        let body = &next.body;
        if body.interfaces != current.interfaces
            || body.boundary_regions != current.boundary_regions
            || body.embedded_edges != current.embedded_edges
            || body.parents.len() != current.parents.len()
            || body.parents.iter().zip(&current.parents).any(|(a, b)| {
                a.id != b.id || a.degrees != b.degrees || a.shape != b.shape || a.knots != b.knots
            })
        {
            return Err(EditError::Correspondence);
        }
        Ok(next)
    }
}
