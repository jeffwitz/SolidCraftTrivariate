# Rolling edge contexts

Capability. Use the existing rolling operator on an audited wide complex.
Keep one row per public situation in this ledger. Examples and their
similarity copies exercise predicates, they do not measure coverage.

| Public situation | Verdict | Reason |
|---|---|---|
| Long plate edge, R1, interior 2/5 to 3/5 | Accepted | Exact straight specialization and a common scaled injectivity witness |
| Same plate, entire edge | Accepted | Original end planes and owner lineages retained |
| Five-volume pocket stock, four exterior edges separately | Accepted | Two parents changed, three untouched, all eight interface records retained |
| Recess wall meeting the partial floor on the selected seam | Refused by the two-prism path | Requires the floor-chain path |
| Radius reaches opposite face | Refused | Insufficient clearance |

## Straight reduction

Use the section constructor on an interior interval and the whole constructor
on the entire edge. For a single trilinear box with constant weights, verify
all eight points, orthogonal chords and rational transverse lengths. Require
strictly positive radius smaller than both lengths. In the inward unit frame
the contact arc has normalized coordinates ((1-t)²,2t²)/(1+t²) relative to
the corner. Subtracting (1,1) gives squared norm one. The homogeneous factor
1-t/2 keeps endpoint gauges equal. Both trims are exact on the input.
Other stocks continue through the existing certified rolling equations.

For the section charts keep the original global proof or its composition with
one positive diagonal output scaling in the dual frame. The factors are upper
rational bounds for the three source chord lengths. Require one witness to
satisfy all strict inequalities across all cells and spans. A positive
diagonal scaling is invertible. No sampling or tolerance change is involved.
Require regular closed spans and verified seams. Analysis accuracy requires
separate evidence.

Run `cargo test --test rolling_context` and `cargo test --test whole_rolling -- --skip generated`.
The long plate variants include all three station axes, both signs, a cyclic
rotation, translation, scale change and an extended aspect ratio.

## Two parents incident on a straight edge

The same whole-edge call now follows an explicit, full interface at the
selection. Require two straight, normal, unit-domain, trilinear prisms,
complete exterior ends and walls, a convex right angle, rational lengths
and positive clearance. Reject ambiguous incidence, embedded edits,
insufficient setbacks and unproved maps. Additional unrelated parents and
partial interfaces away from the contact are allowed.

In the normal section let O be the corner, A and B the two far wall
endpoints, D the far end of the interior diagonal. The regular bilinear
sections are convex. Require both lengths and both inward projections of
D to exceed the radius. The two triangles OAD and ODB contain the setback
square together. The new arc lies inside that square. Split its homogeneous
polygon exactly and move the common seam endpoint to the split point.
The opposite rail is multiplied by the same denominator. This keeps its
parameterization unchanged, including any partial contacts. The untargeted
volumes and all interface records are unchanged. Only the two touched
parents acquire a new span, with a design label on each half of the arc.

Both regular extrusions are certified on closed spans. In section the two
new boundaries cancel on the shared seam and the positively oriented
outer loop bounds exactly the old region minus the corner. Winding number
one and positive local degree give a single cover of the retained section.
Extrusion preserves the two end planes. This local replacement assumes an
originally valid complex. Exact trace and orientation checks apply to the
entire result. No new analysis qualification is implied.

Reproduce with the rolling_context test. For a separate material check run
the wide_columns example on tests/references/rolling_pocket.json with output
prefix pocket and --placed. Then use the whole_fillets example with
`--step pocket.body.json column1/patch0_layer0 2 00 1 1 8 roll`. Against an
OCCT box minus the open recess, filleted independently at the outer edge,
STEP reimport yielded one valid solid and zero measured difference in each
direction. This check is diagnostic.
