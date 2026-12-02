# Closed NURBS cap-edge construction

Kind: Capability.
Base: `origin/main`, `300e68466ef76283363688890370446d31a38464`.
Delivery branch: `codex/nurbs-curved-edge-treatments`.

Status update: the geometric primitives and tests below remain an experimental
checkpoint, not a qualified curved-edge operation on persistent NURBS parents.
The parent-preserving straight-edge route was subsequently integrated into
`main` at `5d088b4` on 2026-12-02. Retain useful contact and knot-placement logic;
any further curved-edge implementation must target authoritative NURBS parents under
[D6](../decisions/2026-12-01-native-nurbs-parents.md) and the
[migration contract](../capabilities/native-nurbs-volumes.md). Temporary Bezier
extraction is allowed; persistent partition growth requires an explicit reason.

The owner requested native curved NURBS edge treatments and a remotely
accessible branch for Luna. This task continues the geometry-first D4 policy;
analysis qualification is deferred. The public request, model schema,
homogeneous integer storage and named tolerances remain the existing ones.

## Construction being implemented

Detect a closed cap-to-wall chain and its orthogonal extrusion collar from
the audited block complex, using exact incidence and source face lineage.
Rebuild its complete axial columns as a source-to-offset band and an
offset-to-original-back-trace residual. This preserves the original boundary
of the collar without requiring a physical setback to be an isoparametric
cut in the old parameterization. Exact mapped cuts maintain interfaces with
untouched neighboring volumes. Replace the band at the selected cap with a
swept meridional fillet or chamfer template.

Curve offsets use the existing exact rational-normal operator and certified
approximation where its output is admitted by all downstream consumers.
No source curve is replaced by a polygon to avoid a refusal. Shared rational
traces must remain the same maps at the same parameters; cancelling common
homogeneous polynomial factors is an exact representation operation.

## Geometric admission

The complete reconstructed collar must retain its source boundary and closed
seam topology, with injective, consistently oriented planar charts. Under
these hypotheses the oriented degree agrees with the admitted original
collar; positive local degree rules out missing or overlapping material.
The meridional template then removes the specified corner inside that
injective chart. Full output incidence, shell closure, provenance and exact
history replay remain required. Boundary parameter collapses are recorded.

An offset certificate alone does not admit a solid. Open curved-chain ends,
unresolved joins, arbitrary spatial edges, failed coverage, integer overflow
and unsupported consumer degree/subdivision budgets retain atomic typed
refusals.

## Qualification and delivery

- Named perforated-plate rim, both caps, fillet and chamfer.
- At least 50 seeded admitted instances, varied dimensions, placements,
  proper axis rotations and uniform scales.
- A genuinely noncircular rational-normal curve, with an independent area,
  perimeter and swept-section volume oracle.
- General non-rational-normal input where certified approximation can be
  assembled; otherwise an explicit, demonstrated refusal boundary.
- Source-curve preservation, exact interfaces, one closed shell, replay,
  tamper rejection and byte-identical refusals.
- Meaningful existing edge/geometry regression gates and published-geometry
  checks; keep known baseline failures visible.
- Publish reviewed code, tests, scope and commands on the remote branch and
  independently fetch its final commit before giving Luna recovery commands.

The circular-rim subset has passing public-operation evidence, but the complete
qualification is unfinished and the noncircular PH case remains a recorded
storage blocker. No result here qualifies the NURBS-parent architecture or
authorizes continued growth of the persistent Bezier partition as its default.
