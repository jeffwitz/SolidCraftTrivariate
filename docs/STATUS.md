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

The V-rep block partition remains internal to the kernel. SolidCraft receives
the design B-rep: faces and edges are grouped by explicit feature and sketch
entity lineage, with exact maps back to V-rep patches. The partition is shown
only in an opt-in diagnostic view. Knot insertion and spans used for geometry
or integration are not new design solids. Report any necessary topology
change explicitly.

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
| Design B-rep export | `export_step` serializes the audited V-rep partition shell and labels faces `feature:block:side` | Separate design-B-rep export grouped only by exact operation/role/sketch-entity lineage, with bidirectional maps to V-rep patches; typed refusal when lineage or exact carriers are missing |
| SolidCraft selection and persistence | SolidCraft 0.51.2 drops semantic STEP face labels. A STEP-free `ImportRecords` cube probe passes face/edge enumeration, selection, recompute, topology-preserving edit, undo/redo and save/reopen; see `docs/cad/solidcraft-direct-records-probe.md` | Connect a kernel-produced design B-rep and `DesignTopologyMap`; qualify semantic identity through topology-changing edits. STEP remains portable export |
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
  labels through `model.faces` or `model.edges`; this blocks STEP as the live
  selection transport. A direct `ImportRecords` route has passed a synthetic
  cube lifecycle probe (enumeration, selection, recompute, geometry edit,
  undo/redo and save/reopen), but no kernel-produced design map has been
  connected and no topology-changing edit has been qualified. See
  `docs/blockers/2026-11-29-edge-step-label-persistence.md` and
  `docs/cad/solidcraft-direct-records-probe.md`. Do not use host-generated
  display names or geometric-only matching as semantic kernel provenance.
- The current STEP writer exports one face per V-rep boundary patch and uses
  coarse labels such as `feature:block:side`; it is not the host design B-rep.
  The kernel needs a separate exact export using explicit
  `(operation, role, sketch entity)` lineage. Existing builders do not
  consistently preserve that tuple to the audited boundary, so missing
  provenance remains a typed export/selection blocker.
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

P0 corpus and P1 identification/curve classification are in progress on
`main`. No generic construction coverage is claimed yet. The source baseline
includes multiple family-specific edge-treatment paths; their current
behavior is historical evidence only until they pass through the generic
request and audit path. The design-B-rep export and provenance map are kernel
work; the plugin must not expose V-rep partition seams as design faces.

## Deferred work

T-splines, THB convergence campaigns and broader multipatch-analysis studies
are out of scope for this edge-treatment campaign.
