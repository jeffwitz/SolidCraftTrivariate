# Connected circular blind-pocket kernel capability

Kind: Capability candidate. The kernel API is publicly registered on this
branch. It has no `NativeHistory`, sidecar or SolidCraft plugin route.

## Base and scope

- Main base: `4b18dac7d505254195e0f63120e79c419f67c7e6`.
- Compact dependency: `luna/compact-blind-pocket` at
  `d09ac04debcff99c53f1718bdb0d62dafe093b87`.
- Composed connected candidate:
  `f4a702bc9d52f8fe4ea618701665ef5708031fee`.
- Original Codex blind-pocket prototype:
  `952fc422b69946dcc0681b59cb9483a575f811a9`.
- The connected branch contains a normal merge of the current compact branch
  tip; no published history was rewritten.

The operator replaces one selected untreated target parent in a structurally
valid connected `NurbsBody`. It creates a temporary one-parent view for the
existing `blind_pocket` constructor, then restores the target's original
lateral interfaces to the generated parents. Every non-target volume is
unchanged.

## Admitted class

- The body passes structural and interface-orientation audits and contains at
  least two parents.
- The selected target is a one-span, degree-one untreated prism supported by
  the standalone blind-pocket constructor. The request uses exact rational
  circle, depth and frame data on quantized input.
- All target interfaces are lateral (normal axis 0 or 1). The cap faces
  required by the existing constructor remain complete single design regions.
- Lateral interface regions may be partial rectangles and may coexist with
  exposed design-boundary regions. Axis swaps and parameter reversals are
  admitted when the input audit accepts them.
- The target has no embedded design edges. Interfaces on either cap and
  self-interfaces are typed refusals.

## Construction and preservation

The adapter represents each target-side interface patch temporarily as a
design-boundary placeholder so the standalone constructor can audit a complete
isolated body. After construction, it matches every placeholder bijectively
by face, side and parameter domain, removes the placeholder from the exterior
boundary, and restores the original interface record. The original neighbor
side, orientation and map remain exact. The complete result is re-audited for
interface maps, coverage and orientation. The input is borrowed immutably, so
refusals are atomic.

The compact constructor is the default. For a compact result, a connected body
with N source parents has N+4 parents. A compact-candidate storage failure may
select the documented regular nine-parent fill, yielding N+8 parents and an
explicit fallback reason. The connected adapter does not hard-code the fill
count for remapping; it uses the delegated created-parent identities.

## Evidence on the composed candidate

The public entry point is
`section_patches::blind_pocket_in_connected_body`. It is registered in the
library module tree, and the integration tests call it through the crate API.

`tests/connected_blind_pocket.rs` contains five tests:

- 50 deterministic two-parent cases varying dimensions, radius, depth,
  upper/lower entry, signed axis-permutation pose, translation and uniform
  scale. Every case has a partial lateral interface, requires `CompactCoons`
  and checks the `N+4` parent count.
- A three-parent/two-neighbor case with a swapped and reversed interface.
- A nonzero-index target used as the second side of two interfaces, including
  an axis-1 swapped/reversed map.
- A connected coefficient-storage fallback witness. The isolated compact-only
  request refuses with `blind_pocket_coefficients_exceed_storage`; the public
  connected operation selects `RegularNine` with the exact fallback reason,
  returns ten parents for N=2, preserves the exact neighbor volume/interface,
  and leaves the source unchanged.
- Atomic near misses for boundary crossing and unsupported cap interfaces.

On the merged tree `f4a702bc9d52f8fe4ea618701665ef5708031fee`, the full compact
and connected targets passed together:

```bash
/usr/bin/time -p env CARGO_TARGET_DIR=/tmp/sct-cargo-connected-compact \
  rtk cargo test --profile iter --locked --offline \
  --test blind_pocket --test connected_blind_pocket -- --nocapture
```

Results: `blind_pocket` 5 passed and 3 ignored (3.14 s test time);
`connected_blind_pocket` 5 passed and 0 ignored (2.75 s test time). Total
command wall time was 100.17 s, including a 94 s incremental library rebuild.
`cargo fmt --all -- --check` and `git diff --check` passed on that tree.
The compact target's two active 50-case generators ran; its ignored tests were
the bounded fallback search and two artifact writers.

The original nine-parent branch had a separate debug-profile prototype run
(`luna/night-connected-pocket`): three tests passed, including 50 generated
instances. That historical result is not used as evidence for the composed
candidate above.

## Exactness, regularity and limits

All geometry/interface comparisons are exact on quantized rational input. The
compact floor inherits its four declared boundary singular parameter edges
from the delegated construction. This adapter does not qualify general
mechanical admissibility. A one-witness OCCT audit is recorded in the compact
capability specification; no independent OCCT import of connected results is
claimed here.

The tested class does not yet include arbitrary interface decompositions,
several neighbors per face beyond the stated witness, interfaces on target
caps, pockets in treated targets, embedded design edges, or general connected
body topologies. NativeHistory, save/reopen, Undo/Redo and the SolidCraft
plugin route are not implemented. The additive persistence contract requires
owner review before those changes.
