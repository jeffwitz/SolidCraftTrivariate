# Claim protocol · couple sketch rails before volumetric partition

Baseline 0d989aee, direct::plan followed by Plan::global(4096).
Use the same inputs, degree, operation order, clearance and APPROX as in
[the global comparison](mixed-global-protocol.md). Change only the
construction of the synchronized sketch rails. Rebuild both variants.
Neither reads the other's output as a target. Do not change the default.

Primary case is the rounded two-cut history. Count the minimum order
across fragments of each join between distinct original pieces. Require
strictly fewer than 170 C⁰ and at least 508 C² on the same 982 joins,
fewer than 110 exterior tangent-plane mismatches on the whole working
net (same independent audit), at most 6231 controls and maximum connected
support at most 64. Report transitions including losses, sizes, axis
counts, remaining mismatches, and the change in fitted volume. This is
a comparison of constructive choices, not a bound on the solution.

Require no extra C⁰ or fewer C² in aggregate on **each** control. Use
the plain history, both circular orientations from global_lines.rs and
50 circular development inputs with scale 1+i%3, shift 3i-41, rotation
on even i and the same LCG with seed 0x9322d107. Reserve ten more with
seed 0x3c9b8e17 and shift 29-7i. Alternate unrounded and rounded (radius
equal to scale) in both series. Freeze code before reserved execution.
No tuning on the reserved results. Include a separate sharp polygon test.

Require identical incidence, event positions, piece types, source
identities and no new stations. Verify all modified cubics against their
source over the full interval and retain the ordering, radius and
coverage checks. Verify extraction with independent column differences,
positive weights, partition of unity and connected supports. Use
analytical circle checks and explicit tangent and corner controls.
Record any failure. Do not infer optimality, mechanics, general history
support or exact recovery of a curve outside the admitted tolerance.
