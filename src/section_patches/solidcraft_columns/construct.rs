//! Shared operation selection. Geometry clients may request a local
//! analysis seam on columns, but cannot select a different CAD route.
use super::*;
use crate::{
    nurbs_body::WideNurbsBody,
    section_patches::{
        columns::{
            placed_cells_wide, sketch_transition, tangent_review, Contact, LayeredSection,
            TangentReview,
        },
        floor_history::{FirstPass, FloorRound},
        SimpleVertex,
    },
};

/// Companion geometry. A layer view never replaces a saved CAD operand.
pub struct Placement {
    pub body: WideNurbsBody,
    pub route: FinishRoute,
    /// Only a layer placement has been through the isolated-vertex
    /// checker here. Other constructors keep their own regularity proof.
    pub layer_contacts: Option<Vec<SimpleVertex>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FinishRoute {
    Sharp,
    Compact,
    Layers,
}

impl FinishRoute {
    pub fn label(self) -> &'static str {
        match self {
            Self::Sharp => "none",
            Self::Compact => "compact",
            Self::Layers => "edge_layers",
        }
    }
}

/// One resource bound and one selection policy for all host adapters.
const ANALYSIS_CELL_LIMIT: usize = 4096;

impl Placement {
    /// Keep stock, support names and edge witnesses in one frame until
    /// the operation is complete. A permutation of physical coordinates
    /// changes neither parametric seams nor singular-vertex coordinates.
    pub fn columns(
        mut body: WideNurbsBody,
        frame: ColumnFrame,
        finish: Option<&FloorRound>,
    ) -> std::result::Result<Self, String> {
        let Some(edit) = finish else {
            frame.restore(&mut body);
            return Ok(Self {
                body,
                route: FinishRoute::Sharp,
                layer_contacts: None,
            });
        };
        if frame == ColumnFrame::default() {
            if let Some((basis, section, local)) = edit.box_section(&body) {
                if let Ok(mut placed) = Self::finish(&section, &local) {
                    if basis.restore(&mut placed.body).is_some() {
                        return Ok(placed);
                    }
                }
            }
            return Self::finish(&body, edit);
        }
        let local = edit.in_frame(frame)?;
        match Self::finish(&body, &local) {
            Ok(mut placed) => {
                frame.restore(&mut placed.body);
                Ok(placed)
            }
            Err(reason) => {
                // Preserve audited world-frame layer placements when
                // a different axis order cannot close the local cover.
                frame.restore(&mut body);
                Self::layers(&body, edit)
                    .map_err(|other| format!("{reason} (world frame: {other})"))
            }
        }
    }

    fn layers(body: &WideNurbsBody, edit: &FloorRound) -> std::result::Result<Self, String> {
        edit.analysis_layers(body, ANALYSIS_CELL_LIMIT)
            .map(|view| Self {
                body: view.body,
                route: FinishRoute::Layers,
                layer_contacts: Some(view.singular_vertices),
            })
            .map_err(String::from)
    }

    fn finish(body: &WideNurbsBody, edit: &FloorRound) -> std::result::Result<Self, String> {
        let completed = |body| Self {
            body,
            route: FinishRoute::Compact,
            layer_contacts: None,
        };
        let compact = || edit.apply(body).map(completed);
        let layers = || Self::layers(body, edit);
        let refused = |a, b| format!("edge layers: {b} (compact: {a})");
        match edit.first_pass(body) {
            FirstPass::Placed(body) => Ok(completed(body)),
            FirstPass::Local => layers().or_else(|b| compact().map_err(|a| refused(a, b))),
            FirstPass::Compact => compact().or_else(|a| layers().map_err(|b| refused(a, b))),
        }
    }
}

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
    Finished {
        bound: Option<String>,
        vertices: Vec<SimpleVertex>,
    },
    Separated,
    EqualBores,
    Skew {
        bound: Q,
    },
    Oblique {
        bound: Q,
    },
    Synchronized {
        bound: Q,
    },
}

pub enum Construction {
    Columns {
        frame: ColumnFrame,
        source: Json,
        finish: Option<FloorRound>,
    },
    Spatial(Spatial),
}
/// One construction and one applicable kind of evidence. A height
/// transition cannot be represented as a line-circle contact list.
pub enum GeometryReview {
    Primary(Placement, Vec<Contact>),
    Transition(TangentReview),
}

#[derive(PartialEq)]
enum Scope {
    Strict,
    Intersections,
    Transitions,
}

impl GeometryReview {
    /// Add verified finite-segment contacts with a construction guide.
    /// These require the final wall placement, unlike adjacent curves.
    pub fn contact_evidence(&self, mut joints: Vec<Json>) -> Json {
        if let Self::Transition(review) = self {
            if let Json::Array(rows) = review.sketch_contacts() {
                joints.extend(rows);
            }
        }
        Json::Array(joints)
    }

    fn primary(self) -> std::result::Result<(Placement, Vec<Contact>), String> {
        match self {
            Self::Primary(body, evidence) => Ok((body, evidence)),
            Self::Transition(_) => Err("height transitions require a separate review".into()),
        }
    }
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
                if finish.as_ref().and_then(FloorRound::bevel_limit).is_some()
                    && profile_limit(&source)
                        .map_err(|_| "invalid source profile")?
                        .is_some()
                {
                    return Err("unqualified composition of bounded supports");
                }
                Ok(Self::Columns {
                    frame,
                    source,
                    finish,
                })
            }
            Err(frame::MIXED) => {
                let limit = finish.as_ref().and_then(FloorRound::profile_limit);
                let mut sharp = Self::Spatial(
                    separated::mixed(&source, true, limit.as_ref())?.ok_or("missing tool axes")?,
                );
                if let Some(edit) = finish {
                    let (_, bound) = sharp.description();
                    let Self::Spatial(part) = &mut sharp else {
                        unreachable!()
                    };
                    let bound = match (bound, edit.bevel_limit()) {
                        (Some(_), Some(_)) => {
                            return Err("unqualified composition of bounded supports")
                        }
                        (None, Some(limit)) => Some(limit.to_string()),
                        (value, None) => value,
                    };
                    let bound = match (&part.method, limit) {
                        (SpatialMethod::Synchronized { .. }, Some(t)) => Some(t.to_string()),
                        _ => bound,
                    };
                    let placed = edit
                        .analysis_layers(&part.body, ANALYSIS_CELL_LIMIT)
                        .map_err(|_| "unresolved named finish on a multi-axis body")?;
                    part.body = placed.body;
                    part.method = SpatialMethod::Finished {
                        bound,
                        vertices: placed.singular_vertices,
                    };
                }
                Ok(sharp)
            }
            Err(e) => Err(e),
        }
    }

    /// Profile enclosures concern the input curves, not a bound on
    /// displacement of an almost tangent intersection.
    pub fn description(&self) -> (&'static str, Option<String>) {
        match self {
            Self::Columns { source, finish, .. } => (
                "columns",
                finish
                    .as_ref()
                    .and_then(FloorRound::bevel_limit)
                    // Invalid intake fails at placement, before publication.
                    .or_else(|| profile_limit(source).ok().flatten())
                    .map(|v| v.to_string()),
            ),
            Self::Spatial(p) => match &p.method {
                SpatialMethod::Finished { bound, .. } => ("edge_layers", bound.clone()),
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

    /// Adjacencies of the selected source profile, before overlay.
    /// These are sketch entity ids, never host face identities. Do not
    /// turn an erased profile edge into a selectable analysis boundary.
    pub fn sketch_joints(&self) -> std::result::Result<Vec<Json>, String> {
        let Self::Columns { source, .. } = self else {
            return Ok(vec![]);
        };
        let (input, _) = units::normalize(source)?;
        let (history, _) = ordered_with_enclosure(&input)?;
        Ok(history
            .into_iter()
            .flat_map(|f| f.joints)
            .map(|j| {
                let [a, b] = j.curves;
                object([
                    ("first", string(a)),
                    ("second", string(b)),
                    ("closing", Json::Bool(j.apex)),
                    ("exact", Json::Bool(j.exact)),
                ])
            })
            .collect())
    }

    /// The same strict host contract as the placed timeline export.
    pub fn build(self) -> std::result::Result<WideNurbsBody, String> {
        Ok(self.place()?.body)
    }
    pub fn place(self) -> std::result::Result<Placement, String> {
        Ok(self.resolve(Scope::Strict)?.primary()?.0)
    }

    /// The caller must expose all intersection records alongside the
    /// candidate, with the original history. Their planar coordinates
    /// are physical millimetres in the columns' right-handed frame.
    /// No overlay with a second approximation or edge finish is implied.
    pub fn review_contacts(self) -> std::result::Result<(Placement, Vec<Contact>), String> {
        self.resolve(Scope::Intersections)?.primary()
    }

    /// Default companion and analysis route. Keep a sharp transition in
    /// its own result, with the original
    /// displacement records and isolated vertices. The caller must
    /// retain the associated design and compare the two solids.
    pub fn review_geometry(self) -> std::result::Result<GeometryReview, String> {
        self.resolve(Scope::Transitions)
    }

    fn resolve(self, scope: Scope) -> std::result::Result<GeometryReview, String> {
        self.resolve_with(scope, |cell, _, frame, finish| {
            Placement::columns(cell.body, frame, finish)
        })
    }

    /// Build the same geometry for the analysis copy. An ordinary column
    /// can need a named face seam before frame restoration. Invoke this
    /// step exactly once, after all choices and movement checks. Its
    /// failure cannot trigger a new partition. Restored transition
    /// surfaces and spatial parents get their windows from the final map.
    pub fn analysis(
        self,
        seams: impl FnOnce(
            LayeredSection<i128>,
            usize,
            ColumnFrame,
            Option<&FloorRound>,
        ) -> std::result::Result<Placement, String>,
    ) -> std::result::Result<GeometryReview, String> {
        if let Self::Spatial(part) = self {
            let route = if matches!(part.method, SpatialMethod::Finished { .. }) {
                FinishRoute::Layers
            } else {
                FinishRoute::Sharp
            };
            let placed = Placement {
                body: part.into_analysis_body().map_err(String::from)?,
                route,
                layer_contacts: None,
            };
            return Ok(GeometryReview::Primary(placed, Vec::new()));
        }
        self.resolve_with(Scope::Transitions, seams)
    }

    fn resolve_with(
        self,
        scope: Scope,
        place: impl FnOnce(
            LayeredSection<i128>,
            usize,
            ColumnFrame,
            Option<&FloorRound>,
        ) -> std::result::Result<Placement, String>,
    ) -> std::result::Result<GeometryReview, String> {
        match self {
            Self::Spatial(part) => Ok(GeometryReview::Primary(
                Placement {
                    body: part.body,
                    route: if matches!(part.method, SpatialMethod::Finished { .. }) {
                        FinishRoute::Layers
                    } else {
                        FinishRoute::Sharp
                    },
                    layer_contacts: match part.method {
                        SpatialMethod::Finished { vertices, .. } => Some(vertices),
                        _ => None,
                    },
                },
                Vec::new(),
            )),
            Self::Columns {
                frame,
                source,
                finish,
            } => {
                // Resolve authored joints before trying unrelated sweep clocks.
                // No retry is possible after the host sees a placement.
                let sharp = scope == Scope::Transitions && finish.is_none();
                let transition = |mut review: TangentReview| {
                    frame.restore(&mut review.body);
                    GeometryReview::Transition(review)
                };
                let tried = if sharp {
                    match sketch_transition(&source) {
                        Ok(Some(review)) => return Ok(transition(review)),
                        result => result.err(),
                    }
                } else {
                    None
                };
                let (cell, contacts) = match placed_cells_wide(&source, None) {
                    Ok(ordinary) => ordinary,
                    Err(first) if sharp => {
                        let review = match tried {
                            Some(reason) => Err(reason),
                            None => tangent_review(&source),
                        };
                        return review
                            .map(transition)
                            .map_err(|e| format!("{first}. Height review: {e}"));
                    }
                    Err(e) => return Err(e.to_string()),
                };
                if !contacts.is_empty() {
                    if scope == Scope::Strict {
                        return Err("host review requires undisplaced contacts".into());
                    }
                    if finish.is_some() {
                        return Err("a moved intersection with a finish needs a joint bound".into());
                    }
                }
                let placed = place(cell, contacts.len(), frame, finish.as_ref())?;
                Ok(GeometryReview::Primary(placed, contacts))
            }
        }
    }
}
