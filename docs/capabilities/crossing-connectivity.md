# Coordinate-free edit diagnostic for shared crossings

Kind: Capability. Frozen reception plan, before inspecting revised connectivity.
Supersedes use of coefficient equality as a topology test, **not** the
[replay and exchange checks](canonical-crossing.md). No change to a solid,
solver, format or admission gate. This is a finite engineering regression,
not a locality, accuracy or performance claim. The five audited revisions,
parent counts, element counts and identical-net counts are already exposed.

## Inputs and predicates

Use the audited nominal design and its four independent edits (depth 39,
height 51, radius 2.1, equal bevel 0.30) from `f810f0e4`. Require native
replay and the corresponding revision digest. Reconstruct the native
adjacency from tensor span succession and oriented partial-face records,
not spatial coincidence. As a within-revision oracle use independently
matched exact corners/traces on the replayed elements, which must give
exactly the same graph. No XYZ, masses, control-net hashes, knot lengths,
parameter intervals, STEP face numbers or CAD parent names may establish a
match **across** revisions. Count failures explicitly.

Report separately:

1. The graph of logical parents (one contact per neighbouring pair), then
   its oriented sides and support labels, ignoring tangential subdivisions.
   Do not infer this from the number of parents or STEP faces.
2. The actual element complex: cell type, oriented face-to-face gluing
   (including local axis swaps and flips) and exposed sides. Exhibit a
   bijection, not just counts, valences or hash equality. Also check the
   induced parent partition, tensor degrees and polynomial/rational family,
   assignments to the generators, and physical roles / operation and
   source-entity ownership. A change to a degree or owner alone is not a
   rewiring. Hold logical chart axes fixed, not spatial axes.
3. An edit with different element counts cannot be a fine isomorphism.
   Compare the ordered constructors, distinguishing ordinary swept sheets,
   turns, rear fill, end transitions, rim strips and treatment sides. Test
   for an exact oriented contraction of **one complete interior sheet**:
   splice opposite sweep ports, verify transverse neighbours and interface
   maps, compare against the other full complex. Retain all possible
   matches and any ambiguity; no greedy nearest neighbours, threshold or
   inference that the subdivision is geometrically removable. Record any
   additional changes. No success if there is just a net count difference.

Use generated oriented complexes (at least 50 seeds with permutations and
motions/scaling), same-count connectivity and orientation changes, differing
roles/types and missing faces as controls. Include an independent positive
sheet subdivision and a case with no such contraction. No projection,
mechanical solve or elapsed-time comparison. Refuse missing, duplicated or
inconsistent incidence. Exact coefficients are still required to reuse a
geometric certificate; neither an isomorphism nor matching constructors
imply equal metrics, quadrature or stiffness.

## Implementation and scope

`cross_incidence.py` accepts canonical, named, wide native revisions only.
It replays the complete certificate, reads each nonzero knot span and uses
its ordered corners **within that replay only** to index a constructor. It
checks the full net. Independently of native neighbours, pair faces by
canonical corners, test the exact trace in a common degree, opposite signs
and the induced permutation of the four face corners. Require agreement
with tensor succession plus the recorded inter-parent rectangles. Ambiguous
or missing occurrences and a failed replay are errors, never edit evidence.
The comparator gets no geometry, source intervals or spatial tolerances.
It is read-only. CAD material and map admission are unchanged. Mechanical
admission and reuse of fields are not evaluated.

`cross_connectivity.py` is an offline diagnostic, not part of the installed
solver. Its admitted complexes are connected, conforming, ordered tensor
hexes from this planner. It tests:

- **Logical contacts.** An exact directed graph isomorphism on distinct
  parents. Retain the set of `(side, other side, corner permutation)` per
  directed contact and the set of `(side, owner)` per parent, separately
  from their multiplicities. This alone does not establish equality of the
  subdivisions of the contact rectangles.
- **Discrete gluing.** Try every possible image of one cell of rare local
  signature, ignoring names. A side fixes its opposite owner and its local
  face map. Propagate over the connected complex, checking every cycle,
  exposed port, corner permutation and the one-to-one condition. The
  correspondence hence includes the induced edges and vertices. Logical
  axes are fixed. A change of local coordinates is not automatically a
  topological change; a negative answer is limited to this stronger test.
- **Attributes under the resulting bijection.** Check the induced parent
  partition and ordered section membership, tensor degrees, constant versus
  varying weights (not a minimal rational degree claim), role and sweep
  axis of the generator, and all external support, feature, operation, role
  and sketch entity labels. A constructor label distinguishes the two
  section zones, cap flags, front offset and miter branches, end layers or
  rim strip and side. This compares discrete construction choices, not a
  symbolic dependency graph or the numerical values of the design.
- **One sheet difference.** Enumerate complete interior planner sheets with
  the required size. A turn is not a product. Check that the transverse
  gluing carries the longitudinal bit unchanged, including transitions
  between core and rim axes. Splice opposite neighbours by composition of
  their face permutations, then check the *entire* resulting complex.
  A repeated-sheet merge additionally needs a side-by-side bijection of
  complete adjacent sheets, identical transverse links, the same parent
  for each pair and agreement of all labels. This operates on incidence
  only. It never removes a knot or changes a geometric support.

## Reproduction

Use the [linked Python paths](linked-thb.md#integration-checks), NetworkX
(tested with 3.6.1), and Matplotlib for the optional 2D figure. From the
repository root, on the five audited **native sidecars**:

```bash
python3 -m unittest -v test_cross_connectivity
out=docs/results/crossing-connectivity
python3 "$H/cross_connectivity.py" "$nominal" "$depth" "$height" "$radius" "$bevel" >build/contacts.json
cmp build/contacts.json "$out/replay.json"
MPLBACKEND=Agg python3 "$H/cross_connectivity_plot.py" "$nominal" "$radius" build/contacts.png
```

If the desktop is not available, regenerate the five sidecars in that order
from the published input (no recipe changes besides the respective edit).
The unit of each change below is a nanometre. File digests must match the
archived report. This does not re-test the application UI.

```bash
mkdir -p build/contacts
python3 - <<'PY'
from pathlib import Path
from hashlib import sha256
from cross_native import compile_native, encode, revise
from test_cross_native import fixture
for dims in ({}, dict(depth_mm=39000000), dict(height_mm=51000000),
             dict(radius_mm=2100000), dict(distance_mm=300000, second_mm=300000)):
    m, _, _audit = compile_native(revise(fixture(), dims))
    data = encode(m)
    p = Path('build/contacts') / f"native-{m['uuid']}-{sha256(data).hexdigest()}.json"
    p.write_bytes(data)
    print(p)
PY
```

See the [finite acceptance record](../results/crossing-connectivity.md).
