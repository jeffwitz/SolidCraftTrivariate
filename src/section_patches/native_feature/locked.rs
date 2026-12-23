//! A through-section policy lives only inside the complete feature revision.
//! Its native geometry, including the saved incidence, must be reproducible.
use super::*;
use crate::section_patches::{
    quality::Failure,
    search::{self, policy, EditError, Realization, Reject},
};

fn edit_refusal(error: EditError) -> &'static str {
    match error {
        EditError::Intake(_) => "locked section edit refused: unsupported definition",
        EditError::ChangedSection => "locked section edit refused: normalized section changed",
        EditError::StaleBody => "locked section edit refused: current body does not match policy",
        EditError::Correspondence => "locked section edit refused: grade or correspondence changed",
        EditError::Proof(Reject::Reserve) => "locked section edit refused: corner reserve lost",
        EditError::Proof(Reject::Arrangement(_)) => {
            "locked section edit refused: retained cuts failed"
        }
        EditError::Proof(Reject::Map(Failure::UncertifiedVolume { .. })) => {
            "locked section edit refused: retained grid cannot certify the volume condition limit"
        }
        EditError::Proof(Reject::Map(Failure::Storage(_))) => {
            "locked section edit refused: retained grid cannot be stored"
        }
        EditError::Proof(Reject::Map(_)) => "locked section edit refused: map proof failed",
    }
}

impl NativeFeature {
    /// Explicit new construction only. Never called by an edit or a reader.
    pub fn compile_locked_section(uuid: String, design: Json) -> Result<Self> {
        policy::check_design(&design)?;
        let plan =
            search::plan_with_bridges(&design).map_err(|_| "no certified polygonal section")?;
        Self::retain_section(uuid, design, &plan.realization, plan.refined.body)
    }

    fn retain_section(
        uuid: String,
        design: Json,
        token: &Realization,
        body: NurbsBody,
    ) -> Result<Self> {
        let record = token.policy(&design, &body)?;
        // Read our own encoding before publishing. Even a certified winner
        // must fit the bounded policy and recover exactly, never approximately.
        let next = Self::locked_revision(&uuid, &design, &record)?;
        if next.body() != &body {
            return Err("section policy lost correspondence");
        }
        Ok(next)
    }

    fn locked_revision(uuid: &str, design: &Json, record: &Json) -> Result<Self> {
        if uuid.len() > 256 || !safe_reference_token(uuid) {
            return Err("empty locked section identity");
        }
        let token = Realization::load(design, record)?;
        let body = token
            .replay(design)
            .map_err(|_| "locked section failed certification")?
            .body;
        if token.policy(design, &body)? != *record {
            return Err("locked section correspondence mismatch");
        }
        let mut section = SectionHistory::definition(design.clone(), false);
        section.locked = Some(record.clone());
        Ok(Self {
            uuid: uuid.into(),
            section,
            history: NativeHistory::new(body)?,
        })
    }

    pub(super) fn read_locked(value: &Json) -> Result<Self> {
        let section = value.field("section")?;
        if value.field("context")?.text()? != policy::CONTEXT
            || !value.field("edits")?.items()?.is_empty()
        {
            return Err("unsupported locked section revision");
        }
        let feature = Self::locked_revision(
            value.field("uuid")?.text()?,
            section.field("base")?,
            section.field("replay")?,
        )?;
        // No importer or allocation based on the untrusted body shape. Compare
        // against the complete canonical serialization, including the digest.
        if feature.to_json() != *value {
            return Err("locked section revision mismatch");
        }
        Ok(feature)
    }

    pub fn is_locked_section(&self) -> bool {
        self.section.locked.is_some()
    }

    pub(super) fn locked_token(&self) -> Result<Realization> {
        Realization::load(
            self.section.base_recipe(),
            self.section
                .locked
                .as_ref()
                .ok_or("no retained section policy")?,
        )
    }

    /// Check both states. A refusal leaves this feature byte-identical.
    pub fn edit_locked_section(&mut self, design: Json) -> Result<()> {
        let token = self.locked_token()?;
        policy::check_design(&design)?;
        let new = token
            .edit(self.section.base_recipe(), self.body(), &design)
            .map_err(edit_refusal)?;
        *self = Self::retain_section(self.uuid.clone(), design, &token, new.body)?;
        Ok(())
    }
}
