# R4: where is unresolved work under imposed platen travel?

**Prioritize the free side of the upper round.** At both integration orders
and for all three saved fields, about 77% of the specified indicator falls
within a 2 mm tube of the tangent transition. This is **not** 77% of the
reaction error. A separate restricted energy experiment failed its gates.
Neither the exponent of a singular field nor the dominant mechanism of the
reaction plateau is established.

[Freeze](platen-residual-map-protocol.md) `5ed2ff23` on `ac169e18` ·
[Replay](../../scripts/experiments/platen_residual_map/README.md) ·
[Scores and gates](platen-residual-map/metrics.json) · [Component maps](platen-residual-map/maps.npz)
· [Restricted check](platen-residual-map/restricted.json) · [Input coefficient hashes](platen-residual-map/inputs.sha256).

![Q2 work indicator at the top and base, depth projection and comparison](platen-residual-map/r4.png)

The three projections use the same logarithmic colour scale. Each pixel
represents a sum assigned to Greville points, not reconstructed stress or a
physical cell integral. The bottom-right panel compares all three methods.

## Fixed fields and independent work tests

No global re-solve or readout of FEM stresses. Use the existing [native U
fields](native-offset-thb.md) and [Cartesian control](cartesian-band-control.md)
with uniform normal travel, free tangents and clamped base. A smooth geometry
can carry a mixed-boundary singularity: reflecting the sliding flat locally
about its plane doubles a tangent material angle to a crack-like angle. The
right-angle bore instead reflects to a half-plane. This argument concerns
local possible modes away from corners, not their amplitudes. The clamped
base is not a sliding symmetry plane.

Use a separate open uniform Q2 tensor grid (83 × 50 × 52 functions) in the
design frame, testing each component. The grid was not adapted to the FEM or
trial residual; its functions need not be orthogonal to the trial space.
Exclude the base, prescribed normal trace on positive overlap with the actual
flat (3,472 scalar traces, checked against surface integrals) and very small
diagonals. 585,325 component tests remain. No applied traction under U.
For each admissible test w use

`indicator = (a(w,u_bulk) + a(w,u_correction))² / a(w,w)`.

This is squared work divided by the corresponding diagonal stiffness. It
ignores coupling between probes. Test supports overlap; sums are neither an
error bound nor contributions to a physical energy decomposition. Do not
compare them as absolute errors between grids.

* Expand the THB coefficients in the existing finest tensor basis. Contract
  mixed derivative products on native positive intervals, splitting at both
  knot lists and additionally at inset and height events of the round.
* Integrate both kinds of additive corrections from their native cut traces
  to their guide ends. Combine the two **signed** terms before squaring.
* Translation and spin defects below 1.2e−8; linear mixed operators checked
  against integrated traces on an independent box. Direct physical stress
  contraction on five rows per order (top, base, free round and both bands)
  agrees in work within 1.8e−13 N. This is an independent contraction, not
  independent geometry or a guarantee of quadrature accuracy. The first
  direct verifier omitted the chart area factor; the band discrepancy led
  to restoring it by the explicit 2D cross product and rerunning both orders.
  The primary assembly already included it. [q6 rows](platen-residual-map/direct6.json)
  · [q9 rows](platen-residual-map/direct9.json).

## Frozen location test: passes

Nearest edge within 2 mm by Euclidean distance of the Greville point in
3D; rectangles analytic, bore sampled at 1,025 parameters per native arc
for labels only. The remainder includes interior and other surfaces.
Percent of total indicator:

| Field | q | Top tangent | Top bore | Base outer | Base bore | Other |
|---|---:|---:|---:|---:|---:|---:|
| THB | 6 | 76.5585 | 0.0039 | 3.6559 | 0.1028 | 19.6789 |
| THB | 9 | 76.5845 | 0.0039 | 3.6606 | 0.1029 | 19.6481 |
| Cartesian | 6 | 76.7745 | 0.0039 | 3.6661 | 0.1031 | 19.4525 |
| Cartesian | 9 | 76.8008 | 0.0039 | 3.6709 | 0.1032 | 19.4213 |
| Offset | 6 | 76.7555 | 0.0039 | 3.6651 | 0.1030 | 19.4724 |
| Offset | 9 | 76.7818 | 0.0039 | 3.6699 | 0.1031 | 19.4413 |

All top shares exceed 50% and twice the combined base. Normalized map L1
changes <0.00288 (limit 0.05), top share changes <0.027 percentage point
(limit 2). The 2 mm tube contains 7,248 of the retained component tests.

**Strong sensitivity to the definition of location.** For bare q9 the top
share at radii 1 / 2 / 3 mm is **0.91 / 76.58 / 84.26%** (combined base
3.13 / 3.76 / 4.39%). The 1 mm labelling would not support dominance. A
Greville point can be outside the solid even though the support intersects
the material. This is not a measurement of a peak at zero physical distance.

### Which modes? Exploratory after q9 (`ebc1bd29`)

For bare q9, 67.10% of the whole score is on 492 normal probes on the last
Z row in the tube. Another 8.44% is on normal probes zero on the whole top
plane, 1.05% tangential. The corresponding 492 probes carry 67.29 / 67.27%
for Cartesian / offset. Their **horizontal supports miss the open flat
rectangle entirely**; their nonzero polynomial trace at top height is over
empty space. They act inside the material on the free round. This suggests
checking resolution of the admissible normal space immediately outside the
platen before blaming the strong condition or changing the CAD fillet.

## Separate restricted energy check: fails (`0d0abf7b`)

Post-selection experiment only. Keep the existing coefficients frozen.
For the 492 vertical probes form their coupled Gram matrix K on nested
rectangles of the round (exact planar polynomial products on each knot
piece, numerical meridian). Check disjointness from the flat and through
opening. With signed work r, minimize `rᵀz + zᵀKz/2` by scaled Cholesky.
Report `rᵀ K⁻¹ r / |D|` as an **energy-equivalent** force difference.
This is not a recomputed platen force: old free coefficients are not in
equilibrium after the correction. No new profile or reaction is accepted.

| q | THB (N) | Cartesian (N) | Offset (N) | Max diagonal disagreement |
|---|---:|---:|---:|---:|
| 6 | 9.93823 | 9.93848 | 9.93846 | **2.882e−4** |
| 9 | 9.93374 | 9.93399 | 9.93396 | 1.312e−7 |

Relative solve residuals below 2e−16; order sensitivity 0.0453% or less.
Two failures: the q6 diagonal disagrees by more than 1e−5, and even the
q9 diagnostic corresponds to only 22.79–22.83% of the L5 excess (23.18–23.21%
vs L4), not the required half. No threshold change or substitute probes.

[Worst q6 row](platen-residual-map/q6-failure.json) (X,Y,Z indices 0,19,51):
62.2525704 from R4 versus 62.2705089 N/mm from the separate Gram rule. Holding
R4 meridian stations fixed, its cosine X substitution reproduces 62.2525704;
using three-point Gauss directly on linear X knot intervals instead gives
62.2705117. Cosine flattening used near projection extrema is not polynomial
exact on the rectangular strips. This explains most of the discrepancy here.
The failure is retained, not repaired by changing the measured rule.

## Decision

R4 supports a localized test, not a conclusion that the 0.97% gap is due to
a square-root singularity. Next compare a fully re-equilibrated nested THB
edge refinement under unchanged strong U with a trace-only release control,
then weak enforcement and matched pressure. Use the predeclared drop and
floor checks; do not identify the Jacobi total with their predicted amplitude.
No solver, CAD or production changes.
