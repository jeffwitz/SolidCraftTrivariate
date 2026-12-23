//! Edit history of vertical edge treatments on a section (owner decision B:
//! treat the section, then replan; local parent edits later).
//!
//! A history is the base section recipe and the ordered treatments, each
//! naming its corner by the persistent entity identifiers of the two edges
//! that meet there. Every state is rebuilt from the base by replaying the
//! treatments, so replacing or removing a treatment replays the later ones.
//! A refused edit leaves the history unchanged (all edits are tentative
//! until the rebuilt body is a valid ring body).

mod floor_pick;
pub use floor_pick::PocketFloorPick;

use super::caps::CapTreatment;
use super::compiled_sweep::{Compiled, CONTEXT, LOCAL};
use super::treatments::{treat_vertex, VertexTreatment};
use crate::edge_ops::{EdgeOperation, RationalMeasure};
use crate::json::{object, Json};
use crate::nurbs_body::NurbsBody;

type Result<T> = std::result::Result<T, &'static str>;

/// Schema of a saved history (`docs/decisions/2026-12-06-section-history-model.md`).
pub const SCHEMA: &str = "section_history_v1";

/// One treated corner, by the persistent identifiers of its two edges.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TreatmentStep {
    pub contour: String,
    pub first: String,
    pub second: String,
    pub operation: EdgeOperation,
}

#[derive(Clone, Debug)]
pub struct SectionHistory {
    base: Json,
    // The full orthogonal definition includes an off-section cut. No
    // separately usable geometric revision exists for the section prefix.
    pub(super) crossing: bool,
    pub(super) station: Option<Json>,
    pub(super) locked: Option<Json>,
    pub(super) sweep: Option<std::sync::Arc<Compiled>>,
    steps: Vec<TreatmentStep>,
    /// Treated cap contours, built after the vertex treatments.
    caps: Vec<CapTreatment>,
    /// The last built body, keyed by the state it was built from.
    built: BuiltBody,
    /// Certificate record of an accepted history read back from a document
    /// (trusted replay); cleared by every edit.
    replay: Option<Replay>,
}

/// What a saved history records about its certified body: the plan
/// variant, the base-plan flag, the digest of the certified body and the
/// validation context. A replay without certification is accepted only
/// when the context is the current one and the rebuilt body has exactly
/// that digest; otherwise the body is certified again.
#[derive(Clone, Debug)]
struct Replay {
    variant: usize,
    on_base: bool,
    digest: String,
    context: String,
}

fn body_digest(body: &NurbsBody) -> String {
    crate::digest::sha256_hex(body.to_json().to_string().as_bytes())
}

/// The value includes the compilation policy, base, steps and caps (the cache and the
/// replay hint are not part of it).
impl PartialEq for SectionHistory {
    fn eq(&self, other: &Self) -> bool {
        self.sweep.as_ref().map(|s| s.local) == other.sweep.as_ref().map(|s| s.local)
            && self.crossing == other.crossing
            && self.station == other.station
            && self.locked == other.locked
            && self.base == other.base
            && self.steps == other.steps
            && self.caps == other.caps
    }
}

type BuiltState = (Json, Vec<TreatmentStep>, Vec<CapTreatment>);

/// Cache of the body of one history state. It never changes the result:
/// a body is returned only for the exact state it was built from.
#[derive(Default)]
struct BuiltBody(std::sync::Mutex<Option<(BuiltState, NurbsBody, usize, bool)>>);

impl Clone for BuiltBody {
    fn clone(&self) -> Self {
        let inner = self.0.lock().map(|g| g.clone()).unwrap_or(None);
        BuiltBody(std::sync::Mutex::new(inner))
    }
}

impl std::fmt::Debug for BuiltBody {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("BuiltBody")
    }
}

/// The cache is not part of the history's value.
impl PartialEq for BuiltBody {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl SectionHistory {
    pub(super) fn definition(base: Json, crossing: bool) -> Self {
        Self {
            base,
            crossing,
            sweep: None,
            station: None,
            locked: None,
            steps: Vec::new(),
            caps: Vec::new(),
            built: BuiltBody::default(),
            replay: None,
        }
    }

    /// A history on a base recipe that builds a valid ring body.
    pub fn new(base: Json) -> Result<Self> {
        let history = Self::definition(base, false);
        history.body()?;
        Ok(history)
    }

    pub(super) fn compile(base: Json) -> Result<Self> {
        let sweep = Some(std::sync::Arc::new(Compiled::new(&base)?));
        Ok(Self {
            sweep,
            ..Self::definition(base, false)
        })
    }

    pub(super) fn with_cavity(&self, cut: Json) -> Result<Self> {
        let compiled = self.sweep.as_ref().ok_or("not a compiled sweep")?;
        let Json::Object(mut fields) = self.base.clone() else {
            return Err("invalid cavity stock");
        };
        if !self.base.field("operations")?.items()?.is_empty() {
            return Err("cannot insert a second cavity");
        }
        fields.insert("operations".into(), Json::Array(vec![cut]));
        let base = Json::Object(fields);
        let sweep = Some(std::sync::Arc::new(compiled.cavity(&base)?));
        Ok(Self {
            base,
            sweep,
            ..self.clone()
        })
    }

    /// Rebuild with the original policy, not the global removal planner.
    /// A replay for a body audit follows exactly the same path as a reload.
    pub(super) fn rebuild_sweep(base: Json, local: bool) -> Result<Self> {
        if !local {
            return Self::compile(base);
        }
        let Json::Object(mut fields) = base else {
            return Err("invalid cavity recipe");
        };
        let Some(Json::Array(mut cuts)) = fields.insert("operations".into(), Json::Array(vec![]))
        else {
            return Err("invalid cavity operations");
        };
        if cuts.len() != 1 {
            return Err("one removal required");
        }
        Self::compile(Json::Object(fields))?.with_cavity(cuts.remove(0))
    }

    pub(super) fn replace_rim(&self, cap: Option<&CapTreatment>) -> Result<Self> {
        if self.sweep.is_none() {
            return Err("not a compiled sweep");
        }
        let mut next = if self.caps.is_empty() {
            self.clone()
        } else {
            Self::rebuild_sweep(
                self.base.clone(),
                self.sweep.as_ref().is_some_and(|s| s.local),
            )?
        };
        let base = next.sweep.as_ref().ok_or("not a compiled sweep")?;
        if let Some(cap) = cap {
            let cut = next
                .base
                .field("operations")?
                .items()?
                .first()
                .ok_or("missing rim operation")?;
            if cut.field("id")?.text()? != cap.contour {
                return Err("unknown compiled rim");
            }
            next.sweep = Some(std::sync::Arc::new(base.with_rim(cap)?));
            next.caps.push(cap.clone());
        }
        Ok(next)
    }

    pub(super) fn set_profile_cut(&mut self, contour: &str, operation: Json) -> Result<()> {
        if self.sweep.is_some() {
            return Err("replace the complete sweep definition");
        }
        let Json::Object(base) = &mut self.base else {
            return Err("section_history_invalid_base");
        };
        let Some(Json::Array(ops)) = base.get_mut("operations") else {
            return Err("section_history_missing_operations");
        };
        if ops
            .iter()
            .any(|op| op.field("operation").and_then(Json::text) != Ok("remove"))
        {
            return Err("profile_cut_requires_subtractive_section");
        }
        if let Some(existing) = ops
            .iter_mut()
            .find(|op| op.field("id").and_then(Json::text) == Ok(contour))
        {
            if existing.field("operation_id")? != operation.field("operation_id")? {
                return Err("profile_cut_identity_mismatch");
            }
            *existing = operation;
        } else {
            ops.push(operation);
        }
        crate::curved_skeleton::certify_separate_cut_loops(&self.base)?;
        self.replay = None;
        Ok(())
    }

    pub(super) fn base_recipe(&self) -> &Json {
        &self.base
    }

    pub fn steps(&self) -> &[TreatmentStep] {
        &self.steps
    }

    /// Generated profiles incident on these original rails. Only use
    /// recorded vertical steps, never a spelling convention on entity IDs.
    pub(super) fn profile_links(
        &self,
        contour: &str,
        picks: &[String],
    ) -> Result<Vec<(String, [String; 2])>> {
        let incident = |s: &&TreatmentStep| {
            s.contour == contour && (picks.contains(&s.first) || picks.contains(&s.second))
        };
        let steps = self.steps.iter().filter(incident).collect::<Vec<_>>();
        if steps.is_empty() {
            return Ok(vec![]);
        }
        let (_, entities) = contours(&self.recipe()?)?
            .into_iter()
            .find(|(id, _)| id == contour)
            .ok_or("section_history_unknown_contour")?;
        let mut links = vec![];
        for step in steps {
            let pair = [step.first.clone(), step.second.clone()];
            let mut matching = entities
                .iter()
                .filter(|e| e.between.as_ref() == Some(&pair));
            let e = matching.next().ok_or("section_pick_unknown_treatment")?;
            if matching.next().is_some() {
                return Err("section_ambiguous_corner");
            }
            if !picks.contains(&e.id) {
                links.push((e.id.clone(), pair));
            }
        }
        Ok(links)
    }

    pub fn caps(&self) -> &[CapTreatment] {
        &self.caps
    }

    /// Height of the section body in millimetres (its caps lie at 0 and at
    /// this height).
    pub fn height_mm(&self) -> Result<f64> {
        match self.base.field("height_mm")? {
            Json::Number(token) => token.parse().map_err(|_| "section_history_height"),
            _ => Err("section_history_height"),
        }
    }

    /// Treat a whole cap contour, or replace the treatment of that contour
    /// and cap; kept only if the rebuilt body is valid.
    pub fn treat_cap(&mut self, cap: CapTreatment) -> Result<()> {
        let mut next = self.clone();
        next.replay = None;
        match next
            .caps
            .iter_mut()
            .find(|c| c.contour == cap.contour && c.upper == cap.upper)
        {
            Some(existing) => existing.operation = cap.operation,
            None => next.caps.push(cap),
        }
        next.body()?;
        *self = next;
        Ok(())
    }

    /// Remove the treatment of a cap contour.
    pub fn remove_cap(&mut self, contour: &str, upper: bool) -> Result<()> {
        let mut next = self.clone();
        next.replay = None;
        let before = next.caps.len();
        next.caps
            .retain(|c| !(c.contour == contour && c.upper == upper));
        if next.caps.len() == before {
            return Err("section_history_unknown_cap");
        }
        next.body()?;
        *self = next;
        Ok(())
    }

    /// The treated recipe: the base with every treatment replayed in order.
    pub fn recipe(&self) -> Result<Json> {
        self.steps.iter().try_fold(self.base.clone(), |recipe, s| {
            treat_vertex(
                &recipe,
                &VertexTreatment {
                    contour: &s.contour,
                    first: &s.first,
                    second: &s.second,
                    operation: s.operation,
                },
            )
        })
    }

    /// The native ring body of the current state.
    pub fn body(&self) -> Result<NurbsBody> {
        self.built().map(|(body, _, _)| body)
    }

    /// Whether the cap treatments are an embedded edit of the base body's
    /// parents (`true`: same plan as the untreated body, parents away from
    /// the treated contours byte-identical) or needed another partition
    /// (`false`, reported to the host as a re-partition).
    pub fn on_base_plan(&self) -> Result<bool> {
        self.built().map(|(_, _, on_base)| on_base)
    }

    /// The body, the plan variant and the base-plan flag of the current
    /// state. A history read back from a document is replayed on its
    /// recorded plan variant without certifying the cap cells again (they
    /// were certified when it was accepted; the host comparison of the
    /// rebuilt boundary still applies); every edit is certified.
    fn built(&self) -> Result<(NurbsBody, usize, bool)> {
        if self.locked.is_some() {
            return Err("a locked section requires the complete revision");
        }
        if self.station.is_some() {
            return Err("a station has no independent base body");
        }
        if self.crossing {
            return Err("the crossing requires its complete definition");
        }
        if let Some(sweep) = &self.sweep {
            if !self.steps.is_empty() || self.caps.as_slice() != sweep.cap.as_slice() {
                return Err("compiled sweep treatment mismatch");
            }
            return Ok(((*sweep.body).clone(), 0, self.caps.is_empty()));
        }
        let state = (self.base.clone(), self.steps.clone(), self.caps.clone());
        if let Ok(guard) = self.built.0.lock() {
            if let Some((key, body, variant, on_base)) = guard.as_ref() {
                if key == &state {
                    return Ok((body.clone(), *variant, *on_base));
                }
            }
        }
        let trusted = match &self.replay {
            Some(r) if !self.caps.is_empty() && r.context == super::jacobian3::context() => {
                let body =
                    super::native::native_body_replayed(&self.recipe()?, &self.caps, r.variant)?;
                (body_digest(&body) == r.digest).then_some((body, r.variant, r.on_base))
            }
            _ => None,
        };
        let (body, variant, on_base) = match trusted {
            Some(t) => t,
            None => {
                let r = super::native_body_capped_reported(&self.recipe()?, &self.caps)?;
                (r.body, r.variant, r.on_base_plan)
            }
        };
        body.validate_structure()?;
        if let Ok(mut guard) = self.built.0.lock() {
            *guard = Some((state, body.clone(), variant, on_base));
        }
        Ok((body, variant, on_base))
    }

    /// Apply `edit` to a copy; keep it only if the replayed body is valid.
    fn tentative(
        &mut self,
        edit: impl FnOnce(&mut Vec<TreatmentStep>) -> Result<()>,
    ) -> Result<()> {
        let mut next = self.clone();
        next.replay = None;
        edit(&mut next.steps)?;
        next.body()?;
        *self = next;
        Ok(())
    }

    /// Add a treatment after the existing ones.
    pub fn push(&mut self, step: TreatmentStep) -> Result<()> {
        self.tentative(|steps| {
            steps.push(step);
            Ok(())
        })
    }

    /// Change the operation of treatment `index` and replay the later ones.
    pub fn replace(&mut self, index: usize, operation: EdgeOperation) -> Result<()> {
        self.tentative(|steps| {
            steps
                .get_mut(index)
                .ok_or("section_history_unknown_step")?
                .operation = operation;
            Ok(())
        })
    }

    /// Remove treatment `index` and replay the later ones.
    pub fn remove(&mut self, index: usize) -> Result<()> {
        self.tentative(|steps| {
            if index >= steps.len() {
                return Err("section_history_unknown_step");
            }
            steps.remove(index);
            Ok(())
        })
    }

    pub fn to_json(&self) -> Json {
        let steps = self.steps.iter().map(step_json).collect();
        // The built body is certified, or verified against a certified
        // digest in the same context.
        let replay = match self.built() {
            Ok((body, variant, on_base)) => object([
                ("plan_variant", Json::Number(variant.to_string())),
                ("on_base_plan", Json::Bool(on_base)),
                ("body_digest", Json::String(body_digest(&body))),
                (
                    "context",
                    Json::String(if let Some(s) = &self.sweep {
                        s.context().into()
                    } else {
                        super::jacobian3::context()
                    }),
                ),
            ]),
            Err(_) => self
                .station
                .as_ref()
                .or(self.locked.as_ref())
                .cloned()
                .unwrap_or(Json::Null),
        };
        let caps = self
            .caps
            .iter()
            .map(|c| {
                object([
                    ("contour", Json::String(c.contour.clone())),
                    (
                        "cap",
                        Json::String(if c.upper { "end" } else { "start" }.into()),
                    ),
                    ("operation", operation_json(c.operation)),
                ])
            })
            .collect();
        object([
            ("schema", Json::String(SCHEMA.into())),
            ("base", self.base.clone()),
            ("treatments", Json::Array(steps)),
            ("caps", Json::Array(caps)),
            ("replay", replay),
        ])
    }

    /// Reopen a saved history; it must rebuild a valid body.
    pub fn from_json(value: &Json) -> Result<Self> {
        let history = Self::parse(value)?;
        history.body()?;
        Ok(history)
    }

    /// Read a saved history without building its body (the native feature
    /// builds its base only when a replay needs it).
    pub(crate) fn parse(value: &Json) -> Result<Self> {
        value.keys(&["schema", "base", "treatments", "caps", "replay"])?;
        if !is_history(value) {
            return Err("section_history_unknown_schema");
        }
        let steps = value
            .field("treatments")?
            .items()?
            .iter()
            .map(step_from_json)
            .collect::<Result<Vec<_>>>()?;
        let caps = value
            .field("caps")?
            .items()?
            .iter()
            .map(|c| {
                c.keys(&["contour", "cap", "operation"])?;
                Ok(CapTreatment {
                    contour: c.field("contour")?.text()?.to_owned(),
                    upper: match c.field("cap")?.text()? {
                        "end" => true,
                        "start" => false,
                        _ => return Err("section_history_unknown_cap_side"),
                    },
                    operation: operation_from_json(c.field("operation")?)?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        if let Ok(context @ (CONTEXT | LOCAL)) =
            value.field("replay")?.field("context").and_then(Json::text)
        {
            let base = value.field("base")?.clone();
            let bare = Self::rebuild_sweep(base, context == LOCAL)?;
            let section = bare.replace_rim(caps.first())?;
            if &section.to_json() != value {
                return Err("compiled sweep section mismatch");
            }
            return Ok(section);
        }
        let history = Self {
            base: value.field("base")?.clone(),
            crossing: false,
            sweep: None,
            station: None,
            locked: None,
            steps,
            caps,
            built: BuiltBody::default(),
            replay: match value.field("replay")? {
                Json::Null => None,
                r => {
                    r.keys(&["plan_variant", "on_base_plan", "body_digest", "context"])?;
                    let on_base = match r.field("on_base_plan")? {
                        Json::Bool(b) => *b,
                        _ => return Err("section_history_replay"),
                    };
                    Some(Replay {
                        variant: r.field("plan_variant")?.number()?,
                        on_base,
                        digest: r.field("body_digest")?.text()?.to_owned(),
                        context: r.field("context")?.text()?.to_owned(),
                    })
                }
            },
        };
        Ok(history)
    }
}

/// The value is a saved section history (by its schema).
pub fn is_history(value: &Json) -> bool {
    value.field("schema").and_then(Json::text) == Ok(SCHEMA)
}

fn measure_json(m: RationalMeasure) -> Json {
    Json::Array(vec![
        Json::Number(m.numerator.to_string()),
        Json::Number(m.denominator.to_string()),
    ])
}

fn measure_from_json(v: &Json) -> Result<RationalMeasure> {
    let pair = v.items()?;
    if pair.len() != 2 {
        return Err("section_history_invalid_measure");
    }
    let (numerator, denominator): (i128, i128) = (pair[0].number()?, pair[1].number()?);
    if numerator <= 0 || denominator <= 0 {
        return Err("section_history_invalid_measure");
    }
    Ok(RationalMeasure {
        numerator,
        denominator,
    })
}

pub(crate) fn operation_json(operation: EdgeOperation) -> Json {
    match operation {
        EdgeOperation::Fillet { radius_mm } => object([
            ("kind", Json::String("fillet".into())),
            ("radius_mm", measure_json(radius_mm)),
        ]),
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => object([
            ("kind", Json::String("chamfer".into())),
            ("setback_first_mm", measure_json(setback_first_mm)),
            ("setback_second_mm", measure_json(setback_second_mm)),
        ]),
    }
}

fn step_json(s: &TreatmentStep) -> Json {
    let operation = operation_json(s.operation);
    object([
        ("contour", Json::String(s.contour.clone())),
        ("first", Json::String(s.first.clone())),
        ("second", Json::String(s.second.clone())),
        ("operation", operation),
    ])
}

pub(crate) fn operation_from_json(op: &Json) -> Result<EdgeOperation> {
    Ok(match op.field("kind")?.text()? {
        "fillet" => {
            op.keys(&["kind", "radius_mm"])?;
            EdgeOperation::Fillet {
                radius_mm: measure_from_json(op.field("radius_mm")?)?,
            }
        }
        "chamfer" => {
            op.keys(&["kind", "setback_first_mm", "setback_second_mm"])?;
            EdgeOperation::Chamfer {
                setback_first_mm: measure_from_json(op.field("setback_first_mm")?)?,
                setback_second_mm: measure_from_json(op.field("setback_second_mm")?)?,
            }
        }
        _ => return Err("section_history_unknown_operation"),
    })
}

fn step_from_json(v: &Json) -> Result<TreatmentStep> {
    v.keys(&["contour", "first", "second", "operation"])?;
    let operation = operation_from_json(v.field("operation")?)?;
    let text = |k: &str| -> Result<String> { Ok(v.field(k)?.text()?.to_owned()) };
    Ok(TreatmentStep {
        contour: text("contour")?,
        first: text("first")?,
        second: text("second")?,
        operation,
    })
}

/// What a picked vertical design edge designates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CornerTarget {
    /// An untreated corner between two consecutive edges of a contour.
    Corner {
        contour: String,
        first: String,
        second: String,
    },
    /// A contact edge of an existing treatment: replace it.
    Treatment(usize),
}

/// A resolved pick and the exact point (millimetres) where the two walls
/// meet, for the host's geometric verification.
#[derive(Clone, Debug, PartialEq)]
pub struct CornerPick {
    pub target: CornerTarget,
    pub point_mm: [f64; 2],
}

struct RecipeEntity {
    id: String,
    ends: [[crate::exact::bezier::Q; 2]; 2],
    between: Option<[String; 2]>,
}

fn affine_point(row: &Json) -> Result<[crate::exact::bezier::Q; 2]> {
    use crate::exact::bezier::Q;
    let c = row.items()?;
    let q = |k: usize| -> Result<Q> { Ok(Q::from_integer(c[k].number::<i64>()?.into())) };
    let w = if c.len() == 3 {
        q(2)?
    } else {
        Q::from_integer(1.into())
    };
    if w <= Q::from_integer(0.into()) {
        return Err("section_history_invalid_control");
    }
    Ok([q(0)? / &w, q(1)? / &w])
}

/// Every contour of a recipe as `(id, entities in order)`.
fn contours(recipe: &Json) -> Result<Vec<(String, Vec<RecipeEntity>)>> {
    let mut list = vec![recipe.field("outer")?.clone()];
    list.extend(recipe.field("operations")?.items()?.iter().cloned());
    list.iter()
        .map(|c| {
            let id = c.field("id")?.text()?.to_owned();
            let entities = if let Ok(nurbs) = c.field("nurbs_entities") {
                nurbs
                    .items()?
                    .iter()
                    .map(|e| {
                        let controls = e.field("controls")?.items()?;
                        let between = match e.field("corner_treatment") {
                            Ok(r) => {
                                let b = r.field("between")?.items()?;
                                Some([b[0].text()?.to_owned(), b[1].text()?.to_owned()])
                            }
                            Err(_) => None,
                        };
                        Ok(RecipeEntity {
                            id: e.field("id")?.text()?.to_owned(),
                            ends: [
                                affine_point(&controls[0])?,
                                affine_point(controls.last().ok_or("section_history_entity")?)?,
                            ],
                            between,
                        })
                    })
                    .collect::<Result<Vec<_>>>()?
            } else {
                let vertices = c.field("vertices")?.items()?;
                let ids = c.field("entity_ids")?.items()?;
                let n = vertices.len();
                (0..n)
                    .map(|i| {
                        Ok(RecipeEntity {
                            id: ids[i].text()?.to_owned(),
                            ends: [
                                affine_point(&vertices[i])?,
                                affine_point(&vertices[(i + 1) % n])?,
                            ],
                            between: None,
                        })
                    })
                    .collect::<Result<Vec<_>>>()?
            };
            Ok((id, entities))
        })
        .collect()
}

/// Pick resolution data of one state: the wall entity of every split-edge
/// STEP face, the contours of the treated recipe and the treatments.
pub struct PickResolver {
    plane_normals: std::collections::BTreeMap<usize, (usize, bool)>,
    face_regions: Vec<usize>,
    floor_rims: Vec<floor_pick::FloorRim>,
    /// Role and sketch entity of every split-edge STEP face.
    faces: Vec<Option<(String, Option<String>)>>,
    contours: Vec<(String, Vec<RecipeEntity>)>,
    steps: Vec<TreatmentStep>,
}

/// A picked cap edge: the contour of its wall and the cap side.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CapPick {
    pub contour: String,
    pub upper: bool,
    pub entity: String,
}

const WALLS: [&str; 4] = ["lateral", "through_wall", "pocket_wall", "blind_wall"];
const CAP_SURFACES: [&str; 2] = ["cap_fillet", "cap_chamfer"];

impl SectionHistory {
    /// The resolver of the current state (one body build).
    pub fn pick_resolver(&self) -> Result<PickResolver> {
        self.resolver_for(&self.body()?)
    }

    /// The resolver of another body of this definition (a native state):
    /// its split-edge faces, this history's contours and vertical steps.
    pub fn resolver_for(&self, body: &NurbsBody) -> Result<PickResolver> {
        let (_, planes, face_regions) = body.split_edge_presentation()?;
        self.resolver_from_faces(body, &planes, face_regions)
    }

    pub(super) fn resolver_from_faces(
        &self,
        body: &NurbsBody,
        planes: &std::collections::BTreeMap<usize, crate::host_planar_faces::PlanePresentation>,
        face_regions: Vec<usize>,
    ) -> Result<PickResolver> {
        let plane_normals = planes.iter().map(|(&i, plane)| (i, plane.normal)).collect();
        let faces = face_regions
            .iter()
            .copied()
            .map(|r| {
                let lineage = &body.boundary_regions.get(r)?.lineage;
                let role = lineage.field("role").ok()?.text().ok()?.to_owned();
                let entity = lineage
                    .field("sketch_entity_id")
                    .ok()
                    .and_then(|e| e.text().ok())
                    .map(str::to_owned);
                Some((role, entity))
            })
            .collect();
        Ok(PickResolver {
            plane_normals,
            faces,
            face_regions,
            floor_rims: Vec::new(),
            contours: contours(&self.recipe()?)?,
            steps: self.steps.clone(),
        })
    }

    /// `pick_resolver()?.resolve(faces)`.
    pub fn corner_between_faces(&self, faces: [usize; 2]) -> Result<CornerPick> {
        self.pick_resolver()?.resolve(faces)
    }
}

impl PickResolver {
    /// Identify an opening by the recorded entry wall and the cut wall.
    /// No height or cap-side convention applies to this pair.
    pub fn transverse_opening<'a>(
        &self,
        feature: &'a super::NativeFeature,
        faces: [usize; 2],
    ) -> Option<&'a str> {
        let region = |i: usize| {
            feature
                .body()
                .boundary_regions
                .get(*self.face_regions.get(i)?)
        };
        for [entry, side] in [faces, [faces[1], faces[0]]] {
            let Ok(key) = super::native_history::lateral_identity(region(entry)?) else {
                continue;
            };
            let wall = region(side)?;
            if wall.lineage.field("role").and_then(Json::text) != Ok("pocket_wall") {
                continue;
            }
            let contour = wall
                .feature
                .strip_prefix("feature/")?
                .strip_suffix("/wall")?;
            let (_, cut) = feature.transverse_profile(contour)?;
            if cut.entry_face_identity == key {
                return Some(&cut.contour);
            }
        }
        None
    }

    pub fn passage_pick(
        &self,
        body: &crate::nurbs_body::NurbsBody,
        faces: [usize; 2],
        ends: [[f64; 3]; 2],
    ) -> Result<Option<[String; 3]>> {
        let get = |i: usize| {
            self.face_regions
                .get(i)
                .and_then(|&r| body.boundary_regions.get(r))
                .ok_or("passage_face")
        };
        super::native_cap::passage::pick(body, get(faces[0])?, get(faces[1])?, ends)
    }
    /// An actual shared host edge inside the same design face. For separate
    /// regions, equal oriented exact plane normals and the common edge prove
    /// coplanarity. Curved carriers require separate evidence.
    pub fn is_planar_partition_seam(&self, body: &NurbsBody, faces: [usize; 2]) -> bool {
        let [a, b] = faces;
        let (Some(ra), Some(rb)) = (self.face_regions.get(a), self.face_regions.get(b)) else {
            return false;
        };
        let (Some(ra), Some(rb)) = (
            body.boundary_regions.get(*ra),
            body.boundary_regions.get(*rb),
        ) else {
            return false;
        };
        ra.feature == rb.feature
            && ra.lineage == rb.lineage
            && self
                .plane_normals
                .get(&a)
                .is_some_and(|normal| self.plane_normals.get(&b) == Some(normal))
    }

    /// Resolve a horizontal edge between a cap face and a wall (or a cap
    /// treatment surface) to the wall's contour and the cap side.
    pub fn resolve_cap(&self, faces: [usize; 2]) -> Result<CapPick> {
        let role = |f: usize| self.faces.get(f).and_then(|x| x.as_ref());
        let (cap, wall) = match (role(faces[0]), role(faces[1])) {
            (Some(a), Some(b))
                if a.0.starts_with("cap_") && !CAP_SURFACES.contains(&a.0.as_str()) =>
            {
                (a, b)
            }
            (Some(a), Some(b))
                if b.0.starts_with("cap_") && !CAP_SURFACES.contains(&b.0.as_str()) =>
            {
                (b, a)
            }
            _ => return Err("section_pick_not_a_cap_edge"),
        };
        let upper = match cap.0.as_str() {
            "cap_end" => true,
            "cap_start" => false,
            _ => return Err("section_pick_not_a_cap_edge"),
        };
        let entity = match wall {
            (r, Some(e)) if WALLS.contains(&r.as_str()) || CAP_SURFACES.contains(&r.as_str()) => e,
            _ => return Err("section_pick_not_a_cap_edge"),
        };
        let contour = self
            .contours
            .iter()
            .find(|(_, es)| es.iter().any(|x| &x.id == entity))
            .map(|(c, _)| c.clone())
            .ok_or("section_pick_unknown_entities")?;
        Ok(CapPick {
            contour,
            upper,
            entity: entity.clone(),
        })
    }

    /// A closed contour created by a native topological operation (a hole
    /// of a through cut): its id and its sketch entities, so its cap edges
    /// resolve like a recipe contour's.
    pub fn add_closed_contour(&mut self, id: &str, entities: &[String]) {
        let zero = || std::array::from_fn(|_| crate::exact::bezier::Q::from_integer(0.into()));
        self.contours.push((
            id.to_owned(),
            entities
                .iter()
                .map(|e| RecipeEntity {
                    id: e.clone(),
                    ends: [zero(), zero()],
                    between: None,
                })
                .collect(),
        ));
    }

    /// Sketch entity ids of a contour, in order.
    pub fn contour_entities(&self, contour: &str) -> Vec<String> {
        self.contours
            .iter()
            .find(|(c, _)| c == contour)
            .map(|(_, es)| es.iter().map(|e| e.id.clone()).collect())
            .unwrap_or_default()
    }

    /// Resolve a vertical design edge picked in the host by its two incident
    /// faces, given as face ordinals of the split-edge STEP (persistent
    /// topological identity of one presentation). The walls' lineage names
    /// their sketch entities; the pick is a corner between two consecutive
    /// entities, or a contact of a treatment profile.
    pub fn resolve(&self, faces: [usize; 2]) -> Result<CornerPick> {
        let entity = |face: usize| -> Result<&String> {
            match self.faces.get(face).ok_or("section_pick_unknown_face")? {
                Some((role, Some(entity))) if WALLS.contains(&role.as_str()) => Ok(entity),
                _ => Err("section_pick_not_a_wall"),
            }
        };
        let (a, b) = (entity(faces[0])?, entity(faces[1])?);
        if a == b {
            return Err("section_pick_inside_one_wall");
        }
        for (contour, entities) in &self.contours {
            let n = entities.len();
            let (Some(i), Some(j)) = (
                entities.iter().position(|e| &e.id == a),
                entities.iter().position(|e| &e.id == b),
            ) else {
                continue;
            };
            let (i, j) = if (i + 1) % n == j {
                (i, j)
            } else if (j + 1) % n == i {
                (j, i)
            } else {
                return Err("section_pick_not_a_corner");
            };
            let point = &entities[i].ends[1];
            if point != &entities[j].ends[0] {
                return Err("section_pick_open_corner");
            }
            let point_mm = [0, 1].map(|k| crate::section_patches::geometry::float(&point[k]));
            let profile = [&entities[i], &entities[j]]
                .into_iter()
                .find_map(|e| e.between.clone());
            let target = match profile {
                Some([first, second]) => CornerTarget::Treatment(
                    self.steps
                        .iter()
                        .position(|s| {
                            &s.contour == contour && s.first == first && s.second == second
                        })
                        .ok_or("section_pick_unknown_treatment")?,
                ),
                None => CornerTarget::Corner {
                    contour: contour.clone(),
                    first: entities[i].id.clone(),
                    second: entities[j].id.clone(),
                },
            };
            return Ok(CornerPick { target, point_mm });
        }
        Err("section_pick_unknown_entities")
    }
}
