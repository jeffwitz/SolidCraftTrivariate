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

**Migration status:** experimental Python runtime, not a Rust-only plugin
path. [U0-R](../decisions/2026-12-21-rust-production.md) requires a Rust
port and end-to-end checks without Python before production delivery. The
optional choice is the profile; both edge treatments are mandatory here.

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

Under [U0-E](../decisions/2026-12-21-deform-before-repartition.md),
[protected outer round edits](protected-rim-layout.md)
now keep an interior layout size separate from the requested radius. A
radius-only edit preserves the oriented partition or fails atomically.
Replaying earlier unpinned revisions still uses their own saved geometry.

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

## Shared desktop reception (2026-12-21)

Engineering checks of the common representation, not a new convergence
study. The document requires its corresponding `native-UUID-DIGEST.json`;
never treat the imported STEP as the model. The same UUID and four design
targets survived the edit. The driver rejected reuse of the old row.

| SHA-256 of audited saved `.sc` | Depth / solve | Free DOFs / energy (N mm) |
| --- | --- | --- |
| `ae7fb3a41601bcd7a137c677fecf5f52b8aadd50626a3c9f2dde2ceed76613e8` | 40 mm, L3/q6 | 375,660 / 1.89491592846 |
| `17109ee87c777ad144fb3d4eaa48d36f26e00f9c804440361d96a11ba3cbf0c6` | 39 mm, L0/q4 | 168,765 / 1.86233323846 |

- At `e356e3f4` the seven `test_cross_native` cases with `SCT_CROSS_OCCT`
  passed, including original and transformed readbacks at both depths.
  `scripts/check_native_feature_document.py` with the wide reader verified
  the revisions and the complete displayed DATA of the two files above.
  SolidCraft measured one closed shell and 226 supports; the two host
  volumes were 166926.145550559 and 167269.834807272 mm³. Neither host
  sampling nor the lower-order quadrature is the geometry oracle.
- The plugin at `64f14674` requested the nominal run. The two revisions
  store 64 parents with 3,170 partial interface records, exposing 6,574
  spans with 18,354 joins. The nominal run has 49,218 THB integration
  spans. The [linked post-solve check](linked-thb.md#integration-checks)
  found identical levels and all 17,792 one-sided stress tensors with
  maximum absolute component difference 2.72e−12 MPa. Reopened the
  completed archive using `--open-current`. The study's `feature.json`
  is a byte-identical input snapshot; no independent `hex.jsonl.gz`.
- The detached FieldCraft edit and the SolidCraft operation table gave
  identical native bytes and STEP DATA at 39 mm. The independent profile
  at `acc70b2f` re-registered that revision with a new key, reported no
  existing result and solved the edited L0/q4 study. Against the previous
  **39 mm L0/q4** regression, identical map digest and levels, maximum
  absolute displacement coefficient difference 6.55e−17 mm. These two
  rows are not a same-resolution comparison. No FEM peak gate is changed.
- Repeated migration and edit with the headless driver in a separate
  workspace. Both sidecars matched the originals byte for byte. The
  workstation transfer bundle (both documents, audited sidecars, STEP
  and digests, no keys) has SHA-256
  `c56166189eccef9ac58677afd71098f0e4e6ddc88680b323afb47a421ec9e5c3`.

### Edit propagation control

The following inventory is the **unprotected** `f810f0e4` control. It is not
the current radius-only edit policy. Retain it to test the distinction
between a fresh layout and a deformation of the saved complex.

**Interpretation corrected.** This section counts exactly reusable maps,
not changed topology. The [coordinate-free check](../results/crossing-connectivity.md)
finds all oriented parent contacts unchanged for all four edits. The radius
edit changes the subdivision by a single repeated sheet, not the whole
constructor graph. Keep both checks; they test different properties.

At `391767f8`, use `--height-mm 51`, `--radius-mm 2.1` or `--bevel-mm 0.30`
instead of `--depth-mm 39` in the headless driver, each on a fresh copy
of the nominal input, not cumulatively. Both bevel setbacks change together.
The driver checks all target identities and all five dimensions, rejects the
stale handle, checks closure and audits the saved copy by full replay. The
separate measurement script first read a list as a dictionary; read the last
entry in the host result array instead. The stopped-companion status request
was refused. With each companion started, all three returned `uncomputed`.
OCCT independently read back the three closed solids. No new solve on these
three edits. SHA-256 of the audited `.sc` copies:

- Height: `21affa60798c9d29197b876ef0234e11c44063af1449d8353c13cab502a90c85`.
- Radius: `a1c50671469dab65fa59efd2474a9451fc53f1ed398879b8d328df01b69b0e67`.
- Bevel: `6783ecd9b31c07f61be0c023f86b4053e6607e9685b890331f09ae5e6681bddb`.
- Transfer bundle: `55aa769dc99726769c2ad6f6efb054316141999cef980f77972d314853c14ccb`.

**Known nonlocal edit.** This is a regression inventory, not a bound or a
claim about other dimensions. Compare the multisets of complete parent
lattices (omit only the name) and of same-degree, same-orientation local
maps after removing homogeneous scale. Count exact coefficient equality,
not physical proximity. All four outputs have 64 parents. Original: 6,574
spans. These counts do not measure changed material, cost or approximation
error; a different parameter clock alone suffices to change a map.

| Single change | Identical parents | Identical spans | Output spans |
| --- | ---: | ---: | ---: |
| Depth 39 | 31 | 4,406 | 6,574 |
| Height 51 | 21 | 4,240 | 6,574 |
| Radius 2.1 | 0 | 8 | 6,336 |
| Bevel 0.30 | 28 | 4,506 | 6,574 |

For the nominal and edited, already audited native JSON files, reproduce
from the repository root with the linked Python paths:

```bash
python3 - "$nominal" "$edited" <<'PY'
from collections import Counter
from pathlib import Path
import json, sys
from src.exact.clamped import primitive, spans

def keys(path):
    body = json.loads(Path(path).read_bytes())['body']
    parents, charts = Counter(), Counter()
    for p in body['parents']:
        parents[json.dumps({k:v for k,v in p.items() if k != 'id'}, sort_keys=True)] += 1
        for _, net in spans(p):
            charts[net.shape, json.dumps(primitive(net))] += 1
    return parents, charts

p, c = keys(sys.argv[1])
q, d = keys(sys.argv[2])
print((p & q).total(), (c & d).total(), d.total())
PY
```

In `recipe_hex/layout.py`, `Sweep` uses the physical radius for its turn
padding, snapped stations, layer count and web limits, including around the
openings. The bevel distance also enters the web and end layers. In
`crossing.py` both enter the miter transition. These couplings explain why
sharing the trivariate does **not** solve protected local replacement. A
future insertion needs a frozen interface contract and a separately
certified transition. Do not copy a previous radius into the physical
supports or interpret this table as a requirement to keep the churn.
