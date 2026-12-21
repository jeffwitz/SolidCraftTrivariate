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
