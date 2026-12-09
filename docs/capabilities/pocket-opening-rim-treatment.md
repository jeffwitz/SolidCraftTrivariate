# Capability: native treatment of a circular blind-pocket opening rim

Kind: Capability. Kernel-only candidate; `NativeHistory`, sidecar persistence,
and the SolidCraft plugin route are not part of this capability.

## Admitted class

- A circular blind pocket created by the public native blind-pocket operator
  in an untreated, single-span quadrilateral prism. The prism may be the
  target of the connected-body operator when it has exact lateral interfaces;
  non-target parents remain untouched.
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

The lower wall-to-floor rim is not admitted. Treatments of that junction,
partial opening contours, interacting treatments, multiple pockets in one
operation, non-circular profiles, and history/plugin integration remain open.

## Qualification

`tests/pocket_opening_rim.rs` contains a deterministic generator of 50
connected two-parent bodies. It varies stock dimensions, circle radius,
pocket depth, entry cap, uniform scale, translation and exact signed axis
permutations. Each generated compact five-parent pocket receives both a
fillet and a symmetric chamfer at a scale-relative size. The test requires all
100 edits to pass, keeps the neighbor and every floor parent byte-identical,
requires exact interface-map equality, preserves parent count and order, and
revalidates the resulting body.

The seeded dimensions range from 6 to 10 mm in the first section direction,
7 to 10 mm in the second, and 8 to 12 mm in stock height, multiplied by a
uniform scale of 1, 2 or 3. The pocket radius is `min(width,height)` divided
by 3, 4 or 5; depths use stock-height fractions 1/4, 1/3, 1/2 or 2/5. The
50 poses cycle through six exact right-handed signed axis permutations,
including axis reversals, with deterministic translations. Upper and lower
entry alternate. Each treatment size is one quarter of the uniform scale.

Near misses require an atomic explicit refusal code when the opposite stock cap is
selected or when the requested treatment reaches the floor. A separate
forced-nine-parent witness checks a native opening chamfer and exact floor
preservation. The generated suite does not include coefficient-overflow
fallback instances, adjacent treatments or blind-floor-edge treatment.

Candidate validation on the tested tree:

```bash
env CARGO_TARGET_DIR=/tmp/sct-pocket-opening-rim-target \
  rtk cargo test --profile iter --locked --offline --test pocket_opening_rim
env CARGO_TARGET_DIR=/tmp/sct-pocket-opening-rim-target \
  rtk cargo test --profile iter --locked --offline --test section_patches \
  -- --exact native_cap_edits_keep_parents_outside_the_support
rtk cargo fmt --all -- --check
git diff --check
```

Results: the new test file passed 2/2 tests (the generated test admits 50/50
cases and 100/100 edits) in 17.64 s test time, 18.83 s wall time on a warmed
`iter` target. The existing native-cap locality regression passed 1/1 test
(69 filtered) in 2.77 s test time, 16.28 s wall time including its test
binary build. Formatting and `git diff --check` passed.
