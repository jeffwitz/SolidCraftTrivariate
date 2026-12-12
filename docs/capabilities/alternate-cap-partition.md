# Alternate cap partitions

Capability. During a reported section rebuild of a complete cap treatment,
try both alternating choices of incoming and outgoing continuations at
reentrant outer corners. The primary ring layout supplies the first two trials.
The alternating strategy requires at least two such corners, counted in contour order
before any cuts. A corner already reached by a compatible cut retains it.
Both phases use the existing exact ray casting and hole avoidance rules.

The original plan indices and priority are unchanged. Extra indices follow
the original list, odd corners reversed first, then even (zero based).
The section source and eligible edit history are required. The low-level
fixed-partition editor cannot replace the underlying partition. This is a
reported section rebuild and can change remote parent identities.

Use the original cap geometry and tolerances. Only the internal cuts change.
Keep the existing patch, determinant and interface checks. Exhaustion retains
the original refusal and the input revision. No change to unequal-radius
junctions, partial edge selections or support for subsequent blind pockets.
Mechanical admission remains independent through certified_spans.

Tests: alternate_corner_plans exercises both phases on 50 seeded transformed
prisms. certified_repartition_after_fixed_plan_refusal covers complete edits
and snapshot replay on the remaining planner cases from the cap T2 sweep.

## Additional cap-only layouts and duplicate elimination

After the two primary phases, try those phases first with junction
candidates, then with rays from the hole. Keep all earlier indices.
These choices alter the patch partition only. They do not define new
fillet transition surfaces or modify the geometric tolerances.

Within one capped search the parsed sketch, extra levels and ordered
treatments are fixed. Once ray casting ends, the remaining computation
depends on the ordered split contours (including source intervals, controls
and lineage), ordered directed cuts and designated corner set. Compare
all three exactly before completing the arrangement. A repeated input
cannot improve a prior failure. A success would already have returned.
Keep the first refusal. No key survives the call or crosses between the
base and capped checks. Replay still resolves the stored index directly.
The tradeoff is temporary memory for one input per distinct trial.

## Corner sectors and oblique frames

The rebuild can next try a reentrant bisector when the ratio of squared
tangent lengths has a rational square root. Equivalently,
for incoming direction u and reversed outgoing direction v, cast along
u + sqrt((u.u)/(v.v)) v. A trial requires a nonzero direction. Outward
trials can also bisect the corners of straight four-piece holes. Curved
hits retain the existing ray endpoint selection and certification rules.

The last candidates use the first oblique straight interior segment.
Sort the absolute tangent components a >= b > 0. Try both orientations
of the rational similarity with rows (a,b), (-b,a), replacing b by -b
for the second. Map all split control numerators, designated corners and
cuts back by the transpose divided by a²+b². Weights and source intervals
are unchanged. Only the cut planner uses these coordinates. All checks
and treatments run in the original coordinates.

For each treated cell, before the tensor determinant, check the actual
end-section tangent sector where both tangents are horizontal. Positive
weights preserve the signs of the oriented homogeneous differences.
A reversed planar orientation times the signed axial derivative gives
a negative determinant at that corner. Checked integer overflow or a
tilted section falls through to the full proof. A constant cap edge
(all controls project to one point) outside the declared rails cannot
meet the strict off-rail certificate. No angular tolerance or blanket
ban on band crossings is used. A zero sector alone does not prove a fold.

For an integer Bernstein determinant restricted to a cell edge with
zero endpoint and negative first inward coefficient, let d be its
degree and B the bit length of the largest coefficient magnitude.
At t = 2^(-(B+d+2)) from the endpoint, divide by (1-t)^d and put
r = t/(1-t). The linear term is at most -r and the tail is bounded
by 2^(B+d) r² < r. Confirm the full determinant exactly at this point.
All other admissibility gates and subdivision depth remain unchanged.

Tests: narrow_corner_witness, cap_preflight_respects_declared_contacts,
thin_cap_folds_are_refuted, cap_sector_replay and make check-cap-history.
