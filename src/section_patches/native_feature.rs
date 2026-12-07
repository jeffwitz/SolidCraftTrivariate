//! A native 2.5D feature: the persistent parametric model of one import
//! (decisions `2026-12-06-native-edit-history.md` A, amended by
//! `2026-12-07-native-history-storage.md`, D-S3.1 to D-S3.3).
//!
//! - **Identity:** a stable UUID assigned by the host adapter.
//! - **Base feature:** the section definition (`SectionHistory` with its
//!   recipe and vertical-edge steps, no cap treatment), built once by the
//!   ring planner, and again only when the section itself changes.
//! - **Native edits:** a `NativeHistory` of cap edits on the successive
//!   native states, with the engine of each state (native parent edit, or a
//!   reported section rebuild after a proven fold, D-S3.2).
//! - **Materialized state:** the current `NurbsBody`, stored with the
//!   definition in one immutable revision (`native_feature_v1`), its SHA-256
//!   digest and the certificate context. It is a certified cache of the
//!   state the definition defines, not a second definition: on a context
//!   mismatch it is rebuilt from the definition and certified again.
//!
//! The revision is a sidecar document of the host's companion directory
//! (D3); the host document carries only a reference (`native_feature_ref_v1`:
//! UUID, revision digest, host feature id). Revisions are immutable and
//! addressed by their digest, so an older host state (undo) still finds its
//! revision.

use super::caps::CapTreatment;
use super::history::{PickResolver, SectionHistory, TreatmentStep};
use super::native_cap::NativeCapSelection;
use super::native_history::{
    EditEngine, NativeEdit, NativeHistory, NativeRequest, Rebuilt, Source,
};
use crate::edge_ops::EdgeOperation;
use crate::json::{object, Json};
use crate::nurbs_body::NurbsBody;

type Result<T> = std::result::Result<T, &'static str>;

/// Schema of a sidecar revision.
pub const FEATURE_SCHEMA: &str = "native_feature_v1";
/// Schema of the reference embedded in the host document.
pub const REFERENCE_SCHEMA: &str = "native_feature_ref_v1";
/// Schema of an identity claim (one per allocated UUID).
pub const IDENTITY_SCHEMA: &str = "native_feature_identity_v1";

/// What a cap request did.
#[derive(Clone, Debug, PartialEq)]
pub struct CapReport {
    /// `added` or `replaced`.
    pub treatment: &'static str,
    /// Index of the edit in the native history.
    pub index: usize,
    pub edit: NativeEdit,
}

#[derive(Clone, Debug)]
pub struct NativeFeature {
    uuid: String,
    section: SectionHistory,
    history: NativeHistory,
}

/// The design feature of a recipe contour's walls (the naming of the native
/// builder).
pub(crate) fn wall_feature(recipe: &Json, contour: &str) -> Result<String> {
    if recipe.field("outer")?.field("id")?.text()? == contour {
        return Ok(format!("outer/{contour}"));
    }
    let known = recipe
        .field("operations")?
        .items()?
        .iter()
        .any(|op| op.field("id").and_then(Json::text) == Ok(contour));
    if !known {
        return Err("native_feature_unknown_contour");
    }
    Ok(format!("feature/{contour}/wall"))
}

/// The recipe contour of a wall design feature.
fn contour_of(feature: &str) -> Result<&str> {
    feature
        .strip_prefix("outer/")
        .or_else(|| {
            feature
                .strip_prefix("feature/")
                .and_then(|f| f.strip_suffix("/wall"))
        })
        .ok_or("native_feature_unknown_wall_feature")
}

/// The section path as the source of a native history: base body and the
/// reported rebuild of a cap request list (S2, plan variants).
struct SectionSource<'a>(&'a SectionHistory);

impl Source for SectionSource<'_> {
    fn base(&self) -> Result<NurbsBody> {
        self.0.body()
    }

    fn rebuild(&self, requests: &[NativeRequest]) -> Result<Rebuilt> {
        let caps = requests
            .iter()
            .map(|(selection, operation)| {
                Ok(CapTreatment {
                    contour: contour_of(&selection.wall_feature)?.to_owned(),
                    upper: selection.upper,
                    operation: *operation,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let r = super::native_body_capped_reported(&self.0.recipe()?, &caps)?;
        Ok(Rebuilt {
            body: r.body,
            variant: r.variant,
            on_base_plan: r.on_base_plan,
        })
    }
}

fn digest(body: &NurbsBody) -> String {
    crate::digest::sha256_hex(body.to_json().to_string().as_bytes())
}

impl NativeFeature {
    /// A new feature from a section recipe (one planner build).
    pub fn new(uuid: String, recipe: Json) -> Result<Self> {
        let section = SectionHistory::new(recipe)?;
        let history = NativeHistory::new(section.body()?)?;
        Ok(Self {
            uuid,
            section,
            history,
        })
    }

    pub fn uuid(&self) -> &str {
        &self.uuid
    }

    /// A copy under another identity (controlled duplication of a host
    /// feature: the two never share a mutable identity).
    pub fn duplicate(&self, uuid: String) -> Self {
        Self {
            uuid,
            ..self.clone()
        }
    }

    /// The current native body.
    pub fn body(&self) -> &NurbsBody {
        self.history.body()
    }

    pub fn edits(&self) -> &[NativeEdit] {
        self.history.edits()
    }

    pub fn section(&self) -> &SectionHistory {
        &self.section
    }

    /// The cap edit of a contour and cap side, if any.
    pub fn cap_index(&self, contour: &str, upper: bool) -> Option<usize> {
        self.edits().iter().position(|e| {
            contour_of(&e.selection.wall_feature) == Ok(contour) && e.selection.upper == upper
        })
    }

    /// Treat a whole cap contour: a new native edit, or the replacement of
    /// the existing edit of this contour and cap (later edits replayed).
    /// All or nothing.
    pub fn cap_edit(
        &mut self,
        contour: &str,
        upper: bool,
        operation: EdgeOperation,
    ) -> Result<CapReport> {
        let source = SectionSource(&self.section);
        let mut next = self.history.clone();
        let (treatment, index) = match self.cap_index(contour, upper) {
            Some(k) => {
                next.replace_with(k, operation, Some(&source))?;
                ("replaced", k)
            }
            None => {
                let selection = NativeCapSelection {
                    wall_feature: wall_feature(&self.section.recipe()?, contour)?,
                    upper,
                };
                next.push_with(selection, operation, Some(&source))?;
                ("added", next.edits().len() - 1)
            }
        };
        let edit = next.edits()[index].clone();
        self.history = next;
        Ok(CapReport {
            treatment,
            index,
            edit,
        })
    }

    /// Remove the cap edit of a contour and cap (later edits replayed).
    pub fn remove_cap(&mut self, contour: &str, upper: bool) -> Result<()> {
        let k = self
            .cap_index(contour, upper)
            .ok_or("native_feature_unknown_cap_edit")?;
        let source = SectionSource(&self.section);
        let mut next = self.history.clone();
        next.remove_with(k, Some(&source))?;
        self.history = next;
        Ok(())
    }

    /// A section change (vertical-edge step added or replaced): the base is
    /// rebuilt by the planner and every native edit replayed on it.
    fn section_change(
        &mut self,
        change: impl FnOnce(&mut SectionHistory) -> Result<()>,
    ) -> Result<()> {
        let mut section = self.section.clone();
        change(&mut section)?;
        let mut history = self.history.clone();
        history.rebase(section.body()?, Some(&SectionSource(&section)))?;
        self.section = section;
        self.history = history;
        Ok(())
    }

    pub fn push_step(&mut self, step: TreatmentStep) -> Result<()> {
        self.section_change(|s| s.push(step))
    }

    pub fn replace_step(&mut self, index: usize, operation: EdgeOperation) -> Result<()> {
        self.section_change(|s| s.replace(index, operation))
    }

    /// Pick resolution on the current native state.
    pub fn pick_resolver(&self) -> Result<PickResolver> {
        self.section.resolver_for(self.body())
    }

    /// The sidecar revision: definition, materialized state, digests.
    pub fn to_json(&self) -> Json {
        let edits = self
            .edits()
            .iter()
            .map(|e| {
                let engine = match &e.engine {
                    EditEngine::NativeParentEdit => {
                        object([("kind", Json::String("native_parent_edit".into()))])
                    }
                    EditEngine::SectionRebuild {
                        variant,
                        on_base_plan,
                        reason,
                    } => object([
                        ("kind", Json::String("section_rebuild".into())),
                        ("plan_variant", Json::Number(variant.to_string())),
                        ("on_base_plan", Json::Bool(*on_base_plan)),
                        ("reason", Json::String(reason.clone())),
                    ]),
                };
                object([
                    (
                        "wall_feature",
                        Json::String(e.selection.wall_feature.clone()),
                    ),
                    (
                        "cap",
                        Json::String(if e.selection.upper { "end" } else { "start" }.into()),
                    ),
                    ("operation", super::history::operation_json(e.operation)),
                    ("engine", engine),
                    (
                        "changed",
                        Json::Array(e.changed.iter().cloned().map(Json::String).collect()),
                    ),
                ])
            })
            .collect();
        object([
            ("schema", Json::String(FEATURE_SCHEMA.into())),
            ("uuid", Json::String(self.uuid.clone())),
            ("section", self.section.to_json()),
            ("edits", Json::Array(edits)),
            ("body", self.body().to_json()),
            ("body_digest", Json::String(digest(self.body()))),
            ("context", Json::String(super::jacobian3::context())),
        ])
    }

    /// The revision's text and its content digest (its sidecar address).
    pub fn revision(&self) -> (String, String) {
        let text = self.to_json().to_string();
        let digest = crate::digest::sha256_hex(text.as_bytes());
        (text, digest)
    }

    /// Read a revision back. The stored state is reused when its digest and
    /// the certificate context match and it carries every recorded edit;
    /// when only the context differs it is rebuilt from the definition and
    /// certified again; any other inconsistency is refused (no guessed
    /// geometry).
    pub fn from_json(value: &Json) -> Result<Self> {
        value.keys(&[
            "schema",
            "uuid",
            "section",
            "edits",
            "body",
            "body_digest",
            "context",
        ])?;
        if value.field("schema")?.text()? != FEATURE_SCHEMA {
            return Err("native_feature_unknown_schema");
        }
        let section = SectionHistory::parse(value.field("section")?)?;
        if !section.caps().is_empty() {
            return Err("native_feature_section_has_caps");
        }
        let edits = value
            .field("edits")?
            .items()?
            .iter()
            .map(edit_from_json)
            .collect::<Result<Vec<_>>>()?;
        let body = NurbsBody::from_json(value.field("body")?)
            .map_err(|_| "native_feature_body_unreadable")?;
        if digest(&body) != value.field("body_digest")?.text()? {
            return Err("native_feature_body_digest_mismatch");
        }
        let uuid = value.field("uuid")?.text()?.to_owned();
        if value.field("context")?.text()? != super::jacobian3::context() {
            // Stale certificates: rebuild the state from the definition.
            let history = replayed(&section, &edits)?;
            return Ok(Self {
                uuid,
                section,
                history,
            });
        }
        check_edits_present(&body, &edits)?;
        Ok(Self {
            uuid,
            section,
            history: NativeHistory::restore(edits, body)?,
        })
    }
}

impl NativeFeature {
    /// The body the definition defines, rebuilt from scratch (planner base,
    /// then every native edit with the same fallback rules), for audits of
    /// the stored state.
    pub fn definition_body(&self) -> Result<NurbsBody> {
        Ok(replayed(&self.section, self.edits())?.body().clone())
    }
}

/// The history of `edits` replayed on the planner base of `section`.
fn replayed(section: &SectionHistory, edits: &[NativeEdit]) -> Result<NativeHistory> {
    let mut history = NativeHistory::new(section.body()?)?;
    let source = SectionSource(section);
    for e in edits {
        history.push_with(e.selection.clone(), e.operation, Some(&source))?;
    }
    Ok(history)
}

/// Every recorded edit has its treatment region on the stored body.
fn check_edits_present(body: &NurbsBody, edits: &[NativeEdit]) -> Result<()> {
    for e in edits {
        let role = match e.operation {
            EdgeOperation::Fillet { .. } => "cap_fillet",
            EdgeOperation::Chamfer { .. } => "cap_chamfer",
        };
        let cap = if e.selection.upper { "end" } else { "start" };
        let present = body.boundary_regions.iter().any(|r| {
            r.feature == e.selection.wall_feature
                && r.lineage.field("role").and_then(Json::text) == Ok(role)
                && r.metadata
                    .field("contact_rails")
                    .and_then(|c| c.field("cap"))
                    .and_then(Json::text)
                    == Ok(cap)
        });
        if !present {
            return Err("native_feature_state_misses_an_edit");
        }
    }
    Ok(())
}

fn edit_from_json(v: &Json) -> Result<NativeEdit> {
    v.keys(&["wall_feature", "cap", "operation", "engine", "changed"])?;
    let engine = v.field("engine")?;
    let engine = match engine.field("kind")?.text()? {
        "native_parent_edit" => {
            engine.keys(&["kind"])?;
            EditEngine::NativeParentEdit
        }
        "section_rebuild" => {
            engine.keys(&["kind", "plan_variant", "on_base_plan", "reason"])?;
            EditEngine::SectionRebuild {
                variant: engine.field("plan_variant")?.number()?,
                on_base_plan: matches!(engine.field("on_base_plan")?, Json::Bool(true)),
                reason: engine.field("reason")?.text()?.to_owned(),
            }
        }
        _ => return Err("native_feature_unknown_engine"),
    };
    Ok(NativeEdit {
        selection: NativeCapSelection {
            wall_feature: v.field("wall_feature")?.text()?.to_owned(),
            upper: match v.field("cap")?.text()? {
                "end" => true,
                "start" => false,
                _ => return Err("native_feature_unknown_cap_side"),
            },
        },
        operation: super::history::operation_from_json(v.field("operation")?)?,
        engine,
        changed: v
            .field("changed")?
            .items()?
            .iter()
            .map(|c| c.text().map(str::to_owned))
            .collect::<std::result::Result<Vec<_>, _>>()?,
    })
}

/// The reference embedded in the host document.
pub fn reference_json(uuid: &str, revision: &str, host_feature: Option<u64>) -> Json {
    object([
        ("schema", Json::String(REFERENCE_SCHEMA.into())),
        ("uuid", Json::String(uuid.into())),
        ("revision", Json::String(revision.into())),
        (
            "host_feature",
            host_feature.map_or(Json::Null, |id| Json::Number(id.to_string())),
        ),
    ])
}

/// A parsed reference: UUID, revision digest, bound host feature.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FeatureReference {
    pub uuid: String,
    pub revision: String,
    pub host_feature: Option<u64>,
}

pub fn is_reference(value: &Json) -> bool {
    value.field("schema").and_then(Json::text) == Ok(REFERENCE_SCHEMA)
}

pub fn reference_from_json(value: &Json) -> Result<FeatureReference> {
    value.keys(&["schema", "uuid", "revision", "host_feature"])?;
    if !is_reference(value) {
        return Err("native_feature_unknown_reference");
    }
    let revision = value.field("revision")?.text()?.to_owned();
    let uuid = value.field("uuid")?.text()?.to_owned();
    let safe = |s: &str| {
        !s.is_empty()
            && s.chars()
                .all(|c| c.is_ascii_alphanumeric() || c == '-' || c == ':')
    };
    if !safe(&uuid) || !revision.starts_with("sha256:") || !safe(&revision) {
        return Err("native_feature_invalid_reference");
    }
    Ok(FeatureReference {
        uuid,
        revision,
        host_feature: match value.field("host_feature")? {
            Json::Null => None,
            v => Some(v.number()?),
        },
    })
}

/// Sidecar path of a revision (immutable, content addressed). Flat at the
/// companion root: the host writes files only into existing folders and the
/// plugin cannot create one.
pub fn revision_path(uuid: &str, revision: &str) -> String {
    format!(
        "native-{uuid}-{}.json",
        revision.trim_start_matches("sha256:")
    )
}

/// Read a revision text after checking its digest against the reference.
pub fn verified_revision(text: &str, reference: &FeatureReference) -> Result<NativeFeature> {
    if crate::digest::sha256_hex(text.as_bytes()) != reference.revision {
        return Err("native_feature_revision_digest_mismatch");
    }
    let json = crate::json::parse(text).map_err(|_| "native_feature_revision_unreadable")?;
    let feature = NativeFeature::from_json(&json)?;
    if feature.uuid != reference.uuid {
        return Err("native_feature_uuid_mismatch");
    }
    Ok(feature)
}

/// Sidecar path of the identity claim of a UUID (written once, when the
/// UUID is allocated; flat, as `revision_path`).
pub fn identity_path(uuid: &str) -> String {
    format!("native-{uuid}-identity.json")
}

/// The identity claim written at `identity_path(uuid)`.
pub fn identity_json(uuid: &str) -> String {
    object([
        ("schema", Json::String(IDENTITY_SCHEMA.into())),
        ("uuid", Json::String(uuid.into())),
    ])
    .to_string()
}

/// The first UUID of the sequence derived from `seed` (`seed`, then
/// `seed|1`, `seed|2`, ...) whose identity claim is not already present
/// (`claimed(path)`). The host gives the plugin no entropy source, so
/// uniqueness holds among the features allocated in one companion
/// directory: two independent features with the same definition and the
/// same host timeline get different UUIDs. A copied document carries the
/// same reference (same lineage); its revisions stay content addressed.
pub fn allocate_uuid(seed: &[u8], mut claimed: impl FnMut(&str) -> bool) -> String {
    (0u64..)
        .map(|k| {
            let mut s = seed.to_vec();
            if k > 0 {
                s.extend_from_slice(format!("|{k}").as_bytes());
            }
            derived_uuid(&s)
        })
        .find(|uuid| !claimed(&identity_path(uuid)))
        .expect("an unbounded sequence has an unclaimed UUID")
}

/// A UUID (RFC 9562 version 8 layout) derived from a digest of `seed`.
pub fn derived_uuid(seed: &[u8]) -> String {
    let d = crate::digest::sha256(seed);
    let mut b = [0u8; 16];
    b.copy_from_slice(&d[..16]);
    b[6] = (b[6] & 0x0f) | 0x80;
    b[8] = (b[8] & 0x3f) | 0x80;
    let h: String = b.iter().map(|x| format!("{x:02x}")).collect();
    format!(
        "{}-{}-{}-{}-{}",
        &h[0..8],
        &h[8..12],
        &h[12..16],
        &h[16..20],
        &h[20..32]
    )
}
