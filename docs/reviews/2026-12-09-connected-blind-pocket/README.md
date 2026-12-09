# Connected circular blind-pocket adapter

Kind: Capability prototype. This is a branch-only adapter over the existing
`blind_pocket` constructor. It is not registered in the public module tree and
has no `NativeHistory`, sidecar or SolidCraft plugin route.

## Base and scope

- Base: Codex prototype `952fc422b69946dcc0681b59cb9483a575f811a9`.
- Original branch: `luna/night-connected-pocket`; its nine-parent checkpoint
  remains available and was not rewritten.
- Compact derivative: `luna/connected-compact-pocket`, based on
  `luna/compact-blind-pocket` at `b664a4e` with the connected adapter commits
  cherry-picked on top.
- In this derivative, one untreated target parent in a connected body is
  replaced by the delegated constructor's default compact result; every
  non-target `NurbsVolume` remains exactly equal to its source value.
- The tested two-parent witness grows from two to six parents (`N + 4`); the
  three-parent/two-neighbor witness grows from three to seven. The adapter
  extracts only the target into a temporary one-parent body and merges the
  delegated parents and interfaces back.

## Admitted prototype class

- The body passes structural and interface-orientation audits and contains at
  least two parents.
- The selected target is a one-span, degree-one untreated prism supported by
  the existing blind-pocket constructor. The circle, depth and frame use exact
  rational values on quantized input.
- The target has at least one incident interface, and every incident interface
  is lateral (normal axis 0 or 1). The cap faces required by the existing
  constructor remain single complete design regions.
- The target has no embedded design edges. Lateral interface regions may be
  partial rectangular subregions and may coexist with exposed design-boundary
  regions on the same target side.
- The target is the only parent replaced. Its neighboring parents and their
  controls, knots and identities are unchanged. Each old interface region is
  mapped to exactly one generated annular parent with its original parameter
  domain and orientation.

This is a demonstrated class, not a fully qualified production capability.
The focused generated test has 50 deterministic instances varying prism
dimensions, circle radius, pocket depth, upper/lower entry, exact rigid
orientation, translation and uniform integer scale. Every generated instance
has one partial lateral interface. A separate three-parent case treats two
distinct target faces; one interface uses an axis swap and a parameter
reversal. On the compact derivative all 50 generated results selected
`CompactCoons` (50/50) with no regular fallback; the multi-neighbor witness
also selected `CompactCoons`. No claim is made for all possible multi-parent
complexes or for arbitrary interface decompositions.

## Construction and checks

The adapter temporarily represents each target-side interface patch as a
design-boundary placeholder so the existing standalone constructor can audit a
complete isolated body. After construction, the placeholders are matched
bijectively by face axis, side, and parameter domain, removed from external
boundary provenance, and restored as interfaces to the untouched neighbors.
The merged body must pass exact interface comparison, complete side coverage,
and opposed-orientation checks.

No tolerance is added. Exactness is on the quantized rational input. Geometric
validity inherits the delegated constructor's certificates: the compact map
with its declared boundary singularities when `CompactCoons` is selected, or
the regular construction on an explicit fallback. The merged body is
rechecked by the topology audit. Mechanical admissibility is not newly
qualified by this adapter.

Typed/string refusals include an invalid input or target, an unconnected
target, cap interfaces, target embedded edges, incomplete target boundary
coverage, self-interfaces, a non-bijective interface transfer,
parent-identity collision,
invalid merged topology/orientation, and every refusal returned by the
existing `blind_pocket` operation (including depth, clearance, frame,
certificate and coefficient-capacity failures). All calls take an immutable
input; refusal leaves it unchanged.

## Validation

The original nine-parent branch's focused run was:

```bash
CARGO_TARGET_DIR=/tmp/sct-cargo-connected-debug rtk cargo test --locked --offline \
  --test connected_blind_pocket -- --nocapture
```

Result: **3 passed**, including all 50 admitted generated instances, the
two-face swapped/flipped interface case, and the atomic near-miss cases; final
test runtime **47.57 s** in the debug profile.

Also passed:

```bash
rtk cargo fmt --all -- --check
rtk git diff --check
```

The focused acceptance tests compare each original and resulting interface
map against the same byte-identical neighbor parent, verify every non-target
`NurbsVolume` is unchanged, and audit the entire output body. Parent-count and
created-ID checks derive from the delegated edit result and do not assume a
fixed fill-parent count.

An earlier iteration had a test-helper compile error and a wrong assertion
about which of the four ring parents carries a side. Both were corrected before
the final passing run. An optimized-profile compile was interrupted before any
test execution and is not counted as validation.

## Compact-stack composition check

The connected adapter was cherry-picked onto the compact constructor stack in
the derivative branch named above. That constructor adds a `PocketConstruction`
result; the adapter now forwards it unchanged. The test asserts five created
parents and `N + 4` for `CompactCoons`, or nine created parents and `N + 8`
for an explicitly reported `RegularNine` fallback. The 50-case connected
generator requires the default compact path for every case, and the two-neighbor
swapped/flipped witness explicitly requires compact mode. All 50 generated
cases passed compact with zero fallback; the N=3 witness also passed with seven
total parents. Exact interface comparisons succeed against unchanged
neighbors, and all non-target volumes compare equal to their source values.
Cap interfaces remain an explicit atomic refusal.

Command and result on branch `luna/connected-compact-pocket`:

```bash
/usr/bin/time -p env CARGO_TARGET_DIR=/tmp/sct-cargo-connected-compact \
  rtk cargo test --profile iter --locked --offline \
  --test connected_blind_pocket -- --nocapture
```

Result after rebase onto compact tip `7d4e415`: **3 passed**;
cargo-reported test runtime **2.70 s**, total command wall time **3.08 s**
(`real 3.08`, `user 3.01`, `sys 0.18`). The first
composition compile exposed a missing `construction` field in the adapter's
result assembly; forwarding the delegated mode fixed it before the passing
run. No plugin, history, public module registration, or STATUS change is part
of this derivative.

## Remaining work

- Register the adapter in the library module tree after the compact-pocket
  branch is integrated.
- Add broader topological generators (multiple lateral interfaces, multiple
  neighbors and nontrivial partial partitions) before claiming qualification.
- Support interfaces on the opposite cap only after proving how the pocket
  floor and connected material are represented there.
- Integrate deterministic replay, history, persistence and host routing in
  separate reviewed work.
