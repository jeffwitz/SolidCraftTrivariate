# Capability: native treatment of a circular blind-pocket opening rim

Kind: Capability. Kernel-only candidate; `NativeHistory`, sidecar persistence,
and the SolidCraft plugin route are not part of this capability.

## Admitted class

- A circular blind pocket created by the public native blind-pocket operator
  in an untreated, single-span rectangular-prism parent. The generated
  connected case has one target prism and one neighboring prism joined by a
  partial exact lateral interface; non-target parents remain untouched.
- The selected design feature is the pocket's four exact `blind_wall`
  boundary regions, and the selected cap is the physical stock face at which
  those regions terminate. The original pocket `PocketFrame` is supplied to
  the treatment operation.
- One circular opening rim receives either a native fillet or a symmetric
  native chamfer. The treatment's vertical extent is strictly less than the
  exact physical distance from the opening to the blind floor.
- The default compact five-parent pocket is qualified by the generated suite.
  A forced regular nine-parent witness is also checked; this does not qualify
  all possible regular-fallback inputs.

The circular profile is read from the stored rational wall traces. Admission
does not depend on fixture names, coordinates, radius values, parent indices,
or a preferred world axis. The exact right-handed frame provides the temporary
section coordinates required by the existing cap editor.

## Construction and preservation

`section_patches::edit_blind_pocket_opening_rim` maps a temporary copy of all
parents into the supplied `PocketFrame`, then delegates classification,
construction and 3D certification to the existing `section_patches::edit_cap`
operator. It maps only the parents reported as changed back to world space;
all other stored parents are copied directly from the input body. It does not
create persistent parents.

The native cap classifier admits the `blind_wall` role only when its exact
vertical parameter domain reaches the selected opening cap. The exact
physical distance from that cap to the wall's opposite endpoint bounds the
vertical treatment extent. A treatment that reaches or crosses the floor is
refused before construction. The floor parent, floor design regions and all
interface maps must remain exactly equal to the pocketed input. The output is
revalidated for structure and interface orientation.

The construction is exact on quantized rational input for the admitted
circular profiles. No geometric tolerance is introduced by this adapter.
The delegated cap editor's exact 3D Jacobian certificate remains mandatory.
No claim is made here about IGA analysis admissibility at parameter
singularities.

## Refusals

The operation refuses atomically when the frame is not exact, orthonormal and
right-handed; the selected feature is not a `blind_wall`; the selected cap is
not the wall's opening (`native_cap_blind_wall_not_at_selected_cap`); the wall
domain or parent is unsupported; the treatment reaches the blind floor
(`native_cap_blind_floor_clearance`); a delegated cap-editor geometric or
coefficient certificate fails; the transformed candidate cannot be
represented in the stored integer format; or the final interface audit
fails. The original body is immutable on both success and refusal.

See [Circular pocket floor chamfer](circular-pocket-floor-chamfer.md) for the deep junction.
For the opening operator,
partial opening contours, interacting treatments, multiple pockets in one
operation, non-circular profiles, and history/plugin integration remain open.

## STEP export status

The native edited bodies are not yet qualified for STEP export. On the
generated connected-body witness, `export_step_split_edges()` refuses the
source, pocket, fillet and chamfer with `nonmanifold split boundary edge`.
The temporary legacy exporter emits importable STEP for the source, pocket and
chamfer, but refuses the fillet with `legacy view incidence: invalid block
net`. FreeCAD 26.3/OCCT read the three emitted files as one valid closed solid;
the pocket and chamfer volumes differed from the independent Rust volume
oracle by about `2.3e-8` relative. The fillet has no STEP output to audit.

This serialization limitation does not invalidate the kernel operation, but
it blocks a complete host workflow. The reproducible ignored regression and
measurements are recorded in
[`docs/blockers/2026-12-09-blind-pocket-rim-step-export.md`](../blockers/2026-12-09-blind-pocket-rim-step-export.md).

## Qualification

`tests/pocket_opening_rim.rs` contains a deterministic generator of 50
connected two-parent bodies. It varies stock dimensions, circle radius,
pocket depth, entry cap, uniform scale, translation and exact signed axis
permutations. Each generated compact five-parent pocket receives both a
  fillet and a symmetric chamfer at the fixed qualified size `radius/16`.
The test requires all 100 edits to pass, keeps the neighbor and every floor
parent byte-identical, requires exact interface-map equality, preserves parent
count and order, and
revalidates the resulting body.

For case index `i`, the fixed initial state is
`0x5c71_0a9d_27e4_b683 XOR ((i+1)*0x9e37_79b9_7f4a_7c15)`; a deterministic
xorshift64 sequence selects the case parameters. The seeded dimensions range
from 6 to 10 mm in the first section direction, 7 to 10 mm in the second, and
8 to 12 mm in stock height, multiplied by a uniform scale of 1, 2 or 3. The
pocket radius is `min(width,height)` divided by 3, 4 or 5; depths use
stock-height fractions 1/4, 1/3, 1/2 or 2/5. The center is eccentric in both
section directions: for each axis it is
`radius + fraction * (dimension - 2*radius)`, with deterministic fractions
1/4 or 3/4. This keeps the complete circle strictly inside the rectangle
while varying its clearance to each side. The seeded pseudorandom sequence
selects among six exact right-handed signed axis permutations, including axis
reversals, and generates translations. Upper and lower entry alternate. The
active generated test uses the fixed ratio `radius/16`. A separate ignored T3
test checks the fixed ratios `radius/12` and `radius/8` on the same 50 cases,
requiring both operations at each ratio to pass (200/200 edits). These are
discrete tested points; they do not prove a continuous maximum size or general
monotonicity. The metamorphic test holds generated case 0 fixed and compares
exact normalized rational parent maps after translation, a signed axis
permutation, and uniform scale ×2. A separate case-index-7 counterexample
(initial state `0xadcac756ddb7562b`) keeps the larger fillet request
`3*radius/16` (1/2 mm): the exact Jacobian certificate returns a
strictly negative cell verdict, reported as `native_cap_cell_folds`, and the
input remains unchanged. This is a certified geometric fold, not a size-limit
refusal. Relative sizes other than the three tested points remain unqualified;
each request must still pass its own geometric certificate.

Near misses require an atomic explicit refusal code when the opposite stock cap
is selected or when the requested treatment reaches the floor. A separate
forced-nine-parent witness checks a native opening chamfer and exact floor
preservation. The generated suite does not include coefficient-overflow
fallback instances, adjacent treatments or blind-floor-edge treatment.

Candidate validation on the tested tree:

```bash
env CARGO_TARGET_DIR=/tmp/sct-pocket-opening-rim-target \
  /usr/bin/time -p cargo test --profile iter --locked --offline --test pocket_opening_rim
env CARGO_TARGET_DIR=/tmp/sct-pocket-opening-rim-target \
  /usr/bin/time -p cargo test --profile iter --locked --offline --test section_patches
rtk cargo fmt --all -- --check
git diff --check
```

Results on the same candidate tree: `pocket_opening_rim` passed 4/4 tests,
including 50/50 generated cases and 100/100 accepted edits, the exact
metamorphic comparison, and the certified-fold counterexample (19.70 s test
time, 21.92 s wall time). `section_patches` passed 41 tests, with 29 existing
diagnostic tests ignored and none failed (82.57 s test time, 82.68 s wall
time). Formatting and `git diff --check` passed.
