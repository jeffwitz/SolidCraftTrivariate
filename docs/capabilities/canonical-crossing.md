# Shared crossing revision (U3 / U4, opt-in)

Kind: Capability. The [U0 decision](../decisions/2026-12-20-single-compiled-volume.md)
applies to the full ordered history admitted by [J3-R](recipe-hex.md) and
[linked THB](linked-thb.md), not arbitrary STEP solids. Require the complete
+Z rectangular extrusion, a through polynomial cubic loop, a second blind
polynomial cubic from −Y, the outer end fillet and the equal-setback
**lateral opening** chamfer. Validate the frame, entry, entities, targets,
clearances, orientation and original sketch/offset bounds. Positive lengths
on the nanometre lattice. Reject extra operations, failed approximation,
unsupported turns, singular or unproved charts and stale operands. No silent
shortening, geometry simplification, profile fallback or paper change.

## Authority and compatibility

Use `native_feature_v1` with a `native_nurbs_body_v1` and a distinct certificate
context. Use the same primitive common-gauge **integer** controls, compact
sorted JSON digest, rational knots and interface rectangles. This is a
**wide reader** in `src/nurbs_body/compiled.py` and `src/exact/clamped.py`;
the older bounded Rust reader cannot open this numeric range. The dedicated
profile is required. No new schema, floating-point coefficient fallback or
persistent span list. The legacy base planner cache is null. The three edit
records describe a single final repartition, not successive application or
minimal change sets. Keep the original target, frame and sketch IDs. Source
intervals and the distinction between ordinary and treated wall remain in
boundary metadata. No embedded crease is introduced.

After the whole-design support proof, pack only complete, equally oriented
neighbours of like family and degree. Shared control rows must match exactly.
Use C0 internal knots and leave partial joins between parents. Reproduce
all native data on audit, not just the envelope. Replay supplies an ephemeral
address permutation and tags. For **every** element require that the actual
stored knot-span extraction equals its certified net in unit corner gauge.
No extra approximation beyond the J3-R support certificates (`APPROX`).
The positive determinant and κ₂ ≤ 50 certificates are on the extracted unit
cubes, not on arbitrarily scaled global parent coordinates. The material and
closure proofs are separate from regularity. Neither establishes accuracy of
an elasticity solution. A failed bound refuses this profile, not all CAD.

STEP uses the oriented restrictions of the saved parents. Merge rectangular
runs within the same parent and design owner only; share oriented edges with
exact common-degree trace checks. STEP coordinates are rounded for exchange,
not used to build the maps. The fitted worker uses only the extracted nets,
refuses an extra `hex.jsonl.gz`, and binds STEP, native revision, job,
coefficients and display in the result. Replaying a certificate is not an
incremental edit optimization. No claim that varying an operation leaves the
rest of this global partition unchanged or that this is a minimum atlas.

## Qualification

Use the [linked Python paths](linked-thb.md#integration-checks) and:

```bash
python3 -m unittest -v test_cross_native
SCT_CROSS_OCCT=/absolute/path/to/occt python3 -m unittest -v test_cross_native
```

The first command exercises 50 seeded wide-integer complexes and their
translated, cyclically rotated, scaled images; all face symmetries, changed
traces, missing spans, malformed knots, labels and failed atomic edits. The
second adds both full depth controls, coefficient replay and OCCT transfer
of the original and moved shapes. Use the standalone STEP solid checker
from the canonical sweep tests. These are storage/adapter cases, **not**
50 new crossed-opening families. Retain the failed fitted peak checks.

Retain the refusal exposed at `c09c7250`: removing the support groups before
packing the transformed complex would make a periodic chain across rim
miters. Cyclic knot chains are not among the admitted clamped parents. Move
the support partition with the controls, never infer it by coordinate order.

## Compatibility view for the desktop

`step(body, compact=False)` retains original degrees and full untrimmed
faces for independent exchange. SolidCraft cannot ingest this wide view:
its plugin command is limited to 1 MiB. On the compact but degree-24
control the host discarded twelve faces touching high-order edges, leaving
an open shell even though OCCT accepted it. Do not solve on this import.

The default view uses the same boundary. Join only between patch corners,
verify each original edge span including the reversed second owner, lower
exact degrees by undoing elevation and checking re-elevation, and use
oriented planes and ruled restrictions with the original endpoints where
identified by exact control identities. Keep all other supports. A trial
using bounding rectangles rather than analytic planes failed the independent
volume gate (0.00676 mm³ in the nominal control); do not loosen it.

Only for polynomial spans above degree 16 in one direction, interpolate
at rational nodes to degree 16 **for exchange only**. Re-elevate the actual
binary64 output coefficients and bound every component of the difference
by one binary64 unit at the maximum absolute boundary control coordinate.
The convex-hull property transfers this bound to the entire span. Reject a
failed proof, two high directions or a non-unit weight on that path. This
is not an exact degree reduction. Both presets are floating-point STEP;
only the native integers are authoritative. Neither view changes the
coefficients of the trivariate or the physical maps used by THB.

At `5f997598`, erasing all face ownership while keeping the parent groups
caused the compatibility writer to combine wall and bevel strips into one
support. The transformed readback failed the unchanged ten-place volume
check (relative error 8.96e-7); the same failure occurs without the motion.
Do not group adjacent patches across a detected tangent-plane break, even
when their names coincide. Triple products of exact endpoint tangents are
only a veto, not a smoothness certificate. Keep the unlabelled control.

## Shared desktop profile

The optional fitted guest embeds only the public key for the companion's
local Ed25519 publication receipts. Its private key is user-only and must
stay outside the shared directory. The guest checks the complete signature,
UUID, revision, step digest and displayed DATA. The kernel alone can publish
a projection after compilation. Never regenerate the boundary from tessellation
or infer the treatment targets from host face numbers. The plugin checks one
closed shell, native support count, the volume within one `host_match(QUANTUM)`
times measured area, both box corners within the same distance and the host's
`on` classification of an interior witness per support before selecting a
study. These are vetoes, not geometric certificates. The complete native
integer lattice remains in the immutable sidecar, not WASM memory.

A one-time migration verifies both the previous sidecar (old kernel) and
its displayed import (guest). An edit uses two explicit steps: request
compilation, then submit the same design row and values after preparation.
The signed response must name the exact source revision and request. Only
then may `timeline.edit` replace the single active import. Invalid or stale
requests do not replace the input. Reject downstream geometry and linked
parameters. A change discards the active selection of study; the dedicated
profile supports the complete base clamp and upper traction, not arbitrary
picked subfaces. FieldCraft edits are detached. Verify the saved document
separately before delivery. No new grants, B-rep operations or automatic
fallback. See the [desktop guide](../rtd/how-to/solidcraft-fieldcraft.rst).

## Reproduction on a fresh machine

Follow the [shared installation](../rtd/how-to/solidcraft-fieldcraft.rst#install-and-reopen-the-fitted-profile).
The isolated workspace is also the profile. For an old copy, prepare
`migrate` then use the headless driver to submit `design-tree` with
`adopt=true`. For a transferred wide sidecar use `register` instead. This
replays the entire certificate with the original filename, UUID, revision
and lattice before issuing a new local projection. Never ship private keys
or copy edit queues. No migration of an arbitrary STEP. With the desktop
closed, after migration the following exercises the same row as the form,
rejects its stale handle and audits the saved copy before publishing it:

```bash
python3 scripts/headless_plugin/shared_crossing.py "$profile" "$part" \
  "$profile/edited.sc" --depth-mm 39
```

Keep the original design and the changed result separate. Run the linked
post-solve check only on the matching pressure L3/q6 study. At most one
active solve per user. Reopen through `--open-current` for the current
revision or `--open-fitted` only for an explicitly detached historical run.
No claim of asynchronous conflict resolution, local edit cost or field
accuracy follows from this adapter test.
