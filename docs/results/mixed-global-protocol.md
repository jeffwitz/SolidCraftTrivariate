# Claim protocol · global cubic joins on mixed sweeps

Reference 6e31a82a, direct plans and Plan::compatible, unchanged. Compare
an optional global layout on the same closed material partition. Count
orders guaranteed for every scalar column between *different* pieces.
For any added spans report them separately and take the minimum order
over the fragments of each old join. Do not count closure cuts as gains.

Primary gate on the rounded two-cut history from the
[direct study](direct-uspline-protocol.md): strictly fewer than 228 C⁰,
at least 479 C², at most 105% of the original 6,535 controls and maximum
support at most 64 elements. Report every downgrade, gains, support
median and maximum and all orders by axis. Record build time as a
diagnostic only. Do not infer area coverage, optimality, mechanics or
admission to another implementation of U-splines.

Require no more C⁰ or fewer C² than compatible on each plain, rounded
and equal-radius circular control (both orientations), the same 50
development pairs as compatible_lines.rs and ten new reserved pairs
using the held transform schedule with LCG seed 0x159e63ad. Commit the
implementation before running the reserved set. A retained incumbent is
a tie and must be identified. No tuning on reserved inputs.

Require unchanged incidence, partition, positive orientation and material
by construction. Reuse the independent column-difference and interior
inversion tests and analytical volume checks on the direct maps. Check
control positivity, unity, local active counts, connected supports,
ordering of changed rails and exact recovery. Refuse invalid input.
For residual sweep failures distinguish physical from homogeneous first
derivatives by exact identities or explicit counterexamples. Publish
limitations and any failed gates. No extrapolation to arbitrary topologies.
