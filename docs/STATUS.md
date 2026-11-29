# Project status

Updated: 2026-11-29. Integration target: `main`. The specification's inspected
reference revision is `87ab5416aba3d353201a53cda9f9df59e1cf5c5a`; the actual
`origin/main` execution base for this campaign was
`24ab67bad1e953c1d6587b2f7bb139b7b9e6552a`. Luna branches are isolated from
that base, and the coordinator reviews ancestry and the complete diff before
authorizing each commit. P0 review is targeted for 2026-11-30.

## Current goal

Complete the generic native chamfer and fillet path in the Rust trivariate
kernel and SolidCraft adapter. Requests act on an audited native block
complex, not on recipe names or fixture dimensions. Refusals are typed and
atomic. The plugin maps persistent host selections to the kernel API, shows
the result status, and never substitutes a host B-rep operation silently.

The invariant is to preserve the logical design-volume partition and stable
identities wherever the construction permits. Knot insertion and spans used
for geometry or integration are not new design solids. Report any necessary
topology change explicitly.

Read the normative [edge-treatment capability contract](capabilities/edge-treatments.md)
and the ordered [implementation plan](cad/edge-treatments-plan.md).

## Fixed owner decisions

| ID | Decision |
|---|---|
| D1 — ownership | The kernel owns native bodies. A host-only operation on one changes its visible status to `host only`. Mechanical solves require a native body. |
| D2 — approximation | Certified approximation defaults to `APPROX = 1 µm`. It is configurable per request. A value above 10 µm requires an explicit request field. |
| D3 — persistence | Store the native operand in a sidecar in the document companion directory, keyed by host feature identity and content hash. STEP carries only the key and hash. Continue reading legacy STEP-comment operands. |
| D4 — regularity | CAD edits default to geometric mode: the Jacobian may vanish on a declared contact rail and nowhere else. Analysis mode requires a strict positive-Jacobian certificate on every closed span; otherwise return a typed refusal. This is the campaign admission policy, not a claim that every singular IGA map is invalid. |
| D5 — order | Qualify lines and circular arcs first, certified offsets of general rational curves next, and vertex junctions last. |

## Capability matrix

| Capability | Status at baseline | Campaign target |
|---|---|---|
| Affine cell edge edit | Local cell construction exists | Use only as a kernel primitive behind audited-complex admission |
| Bracket cap rails and inner return | Fixture-specific paths exist | Route through generic edge-span construction and remove special paths |
| FieldCraft bore mouths | Fixture-specific path exists | Route through generic operator |
| Annulus rims | Family-specific paths exist | Qualify through generic operator with declared contact rails |
| S3 stock rim and offset rail | Family-specific path exists | Use certified curve/frame construction or typed refusal |
| SolidCraft selection and persistence | One 0.51.2 STEP import exposes generated names instead of semantic STEP labels; name persistence and sidecar remain unverified | Persistent identity, visible status, atomic edit, undo/redo, save/reopen |
| General 3D junctions | No campaign-wide coverage | Support the declared junction set; typed refusal for the rest |

## Team and branches

The coordinator owns the frozen API, `lib.rs`, `main.rs`, `Makefile`, plugin
manifest, `docs/STATUS.md`, merges and reports. Reviewed local work on `main`
currently includes the P0 audit foundations, the new-additions generality
ratchet, and strict import support for the observed SolidCraft 0.51.2 history
format. The 0.51.2 import commit also records the STEP face-label persistence
blocker at `docs/blockers/2026-11-29-edge-step-label-persistence.md`. These
changes have passed the current full `make check`; the frozen edge-campaign
corpus and its final P0 manifest/replay are still pending integration.

Initial isolated branches:

- `codex/edge-foundations`: shared exact arithmetic, named tolerances,
  family-independent complex audit and invariance harness.
- `codex/edge-corpus`: frozen corpus, generated cases, independent oracles,
  campaign runner and coverage report.

After P0, launch `codex/edge-identification` and `codex/edge-curves`; then
construction, section and plugin branches in dependency order. The first
gate's required exit evidence and target date are listed above.

## Open blockers

- The current SolidCraft 0.51.2 STEP import did not expose semantic STEP face
  labels through `model.faces` or `model.edges`. The single-build probe and
  its limits are recorded in
  `docs/blockers/2026-11-29-edge-step-label-persistence.md`. Persistence of
  generated host names through recompute, split, edit, and save/reopen is not
  yet qualified; do not rely on those names or substitute geometric-only
  identity.
- The existing parametric NURBS constructor is an unintegrated, restricted
  port. Its certificate, circle admission, sampled frame and tolerance
  mismatch must be addressed before it can be reused.
- A locally valid treated map does not prove a valid edited solid. Every
  accepted result still needs exact interface conformity, shell closure,
  family-appropriate material coverage and independent geometry checks.
- The campaign does not claim universal arbitrary-3D rolling-ball blends.
  Any unadmitted edge or junction receives a typed refusal and is counted in
  coverage.

## Current campaign stage

P0 is in progress on `main`. No generic construction coverage is claimed yet.
The source baseline includes multiple family-specific edge-treatment paths;
their current behavior is historical evidence only until they pass through
the generic request and audit path. The frozen corpus generator, invariance
catalogue, bounded smoke and final public build/audit qualification must be
integrated before construction measurements begin.

## Deferred work

T-splines, THB convergence campaigns and broader multipatch-analysis studies
are out of scope for this edge-treatment campaign.
