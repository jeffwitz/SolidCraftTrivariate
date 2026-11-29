# Decision: version the audited model with design lineage

**Status:** approved for this campaign by the owner's instruction to resume the supplied design-B-rep addendum with Luna agents.
**Date:** 2026-11-29
**Scope:** schema support for builder-authored design-face lineage only.

## Decision

Version the audited model format to carry a `LineageKey` on each exterior
design-face patch. The key contains the generating operation identity, a
coordinator-owned role, and the source sketch entity ID when applicable.
Builders assign the key during construction. This is metadata on the audited
boundary and does not alter block geometry, the V-rep partition, its
certificates, or the existing partition-shell STEP export.

Legacy models without lineage remain valid audited V-reps. Design-B-rep and
semantic SolidCraft selection requests on those models return
`LineageUnavailable`; no lineage is guessed after construction.

## Compatibility and validation

- Preserve legacy model parsing and audits when the lineage field is absent.
- Emit the new schema version only when the lineage representation is present.
- Reject malformed, partial or multiply-owned lineage atomically.
- Thread lineage first through the polygon sketch planner, then face-profile
  extrusion and circular polygon builders.
- Require transform invariance and exact subdomain coverage for patches that
  span multiple source entities.

## Explicitly not decided

This decision does not approve D6. Host downstream-reference handling remains
pending explicit owner confirmation. It also does not approve a general host
identity source; the R1/R2 probes must qualify one without silent rebinding.
