# Alternate cap partitions

Capability. During a reported section rebuild of a complete cap treatment,
try both alternating choices of incoming and outgoing continuations at
reentrant outer corners. The primary ring layout supplies the first two trials.
The operation requires at least two such corners, counted in contour order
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
