//! Shared operation selection. Geometry clients may request a local
//! analysis seam on columns, but cannot select a different CAD route.
use super::*;
use crate::{
    nurbs_body::WideNurbsBody,
    section_patches::{columns::placed_cells_wide, floor_history::FloorRound},
};

pub struct Spatial {
    pub body: WideNurbsBody,
    pub(super) method: SpatialMethod,
}
impl Spatial {
    /// Only the analysis copy may replace a backing cap with regular charts.
    pub fn into_analysis_body(self) -> Result<WideNurbsBody> {
        if matches!(self.method, SpatialMethod::Synchronized { .. })
            && self
                .body
                .parents
                .iter()
                .any(|p| p.degrees[0] > 1 && p.degrees[1] > 1 && p.degrees[2] == 1)
        {
            crate::section_patches::analysis_caps::prepare(self.body)
        } else {
            Ok(self.body)
        }
    }
}

pub(super) enum SpatialMethod {
    Separated,
    EqualBores,
    Skew { bound: Q },
    Oblique { bound: Q },
    Synchronized { bound: Q },
}

pub enum Construction {
    Columns {
        frame: ColumnFrame,
        source: Json,
        finish: Option<FloorRound>,
    },
    Spatial(Spatial),
}
impl Construction {
    pub fn plan(input: &Json) -> Result<Self> {
        let split = FloorRound::split(input)?;
        let (source, finish) = match split {
            None => (input.clone(), None),
            Some((prefix, finish)) => (prefix, Some(finish)),
        };
        Self::from_operations(source, finish)
    }

    pub fn from_operations(source: Json, finish: Option<FloorRound>) -> Result<Self> {
        match ColumnFrame::align(&source) {
            Ok((frame, source)) => {
                if finish.is_some() && frame != ColumnFrame::default() {
                    return Err("a transverse finish requires world-space selection");
                }
                Ok(Self::Columns {
                    frame,
                    source,
                    finish,
                })
            }
            Err(frame::MIXED) => {
                if finish.is_some() {
                    return Err(
                        "a finish spanning multiple tool frames requires world-space selection",
                    );
                }
                Ok(Self::Spatial(
                    separated::mixed(&source, true)?.ok_or("missing tool axes")?,
                ))
            }
            Err(e) => Err(e),
        }
    }

    /// Profile enclosures concern the input curves, not a bound on
    /// displacement of an almost tangent intersection.
    pub fn description(&self) -> (&'static str, Option<String>) {
        match self {
            Self::Columns { .. } => ("columns", None),
            Self::Spatial(p) => match &p.method {
                SpatialMethod::Synchronized { bound } => {
                    ("synchronized_sweeps", Some(bound.to_string()))
                }
                SpatialMethod::Oblique { bound } => ("oblique_drill", Some(bound.to_string())),
                SpatialMethod::Skew { bound } => ("oblique_pair", Some(bound.to_string())),
                SpatialMethod::EqualBores => ("exact_crossed_bores", None),
                SpatialMethod::Separated => ("separated_sweeps", None),
            },
        }
    }

    /// The same strict host contract as the placed timeline export.
    pub fn build(self) -> std::result::Result<WideNurbsBody, String> {
        match self {
            Self::Spatial(part) => Ok(part.body),
            Self::Columns {
                frame,
                source,
                finish,
            } => {
                let (cell, contacts) =
                    placed_cells_wide(&source, None).map_err(|e| e.to_string())?;
                if !contacts.is_empty() {
                    return Err("host review requires undisplaced contacts".into());
                }
                let mut body = cell.body;
                if let Some(edit) = finish {
                    body = edit.apply(&body)?;
                }
                frame.restore(&mut body);
                Ok(body)
            }
        }
    }
}
