# Claim freeze: R4, weak work on the existing native U fields

Before computing maps, `ac169e18`, one known part. Frozen [native U](native-offset-thb.md)
and [matched control](cartesian-band-control.md). No marking from FEM. Primary
bare q9, hold Cartesian and fitted corrections for replication; mandatory q6
repeat on all three. No new solve. Same top normal displacement (free tangent),
bottom clamp, no applied tractions. Not a pressure comparison.

Test all three components of open uniform tensor Q2 splines (ceil of each box
length / 1 mm spans) in the design frame, independent of the trial knot lists.
Exclude bottom trace, positive-overlap platen normal trace and energies below
or equal to 1e-11 of the largest diagonal. Compute signed internal work with
**both** global and local parts of each field before squaring. Native interval
rule at the corresponding order with test and trial knots; same native wall
clipping for collar cross terms. Check positive area trace mask, rigid and
linear fields, compare to an independent direct evaluation for selected rows.
Archive sums of squared work divided by individual diagonal work. This Jacobi
indicator is basis dependent and nonadditive as an error estimate. Not an
energy bound, a pointwise equilibrium residual or a refinement calculation.

Assign each test by its Greville point to nearest edge group if within 2 mm
Euclidean distance: outer boundary of inset flat top (tangent), top bore
(free right angle), outer bottom rectangle (clamped/free), bottom bore
(clamped/free), else remainder. Report 1 and 3 mm sensitivity, counts,
component totals and spatial maps. Use actual bore outline (dense samples
allowed for labels only). Hypothesis for prioritization: tangent perimeter
alone accounts for >50% of total score and more than twice the combined
base at both orders in all arms. Require q6/q9 normalized map L1 <=0.05
per arm and primary share change <=2 percentage points. Otherwise no stable
dominance conclusion. Disclose all failures; location alone never confirms
a singular exponent, edge error fraction, or reaction mechanism.

Future R1–R3 decision rule (no measurements here): nested edge-only halving
at fixed strong U. Let E_k be excess reaction magnitude vs Uref L5. Fit
A=2(E0-E1), floor B=2E1-E0 before reading R2,R3. For the dominant h-term
model require A >= 0.5 E0, B >= -0.05 E0, positive step drops, each successive
drop ratio in [0.30,0.70] and R2,R3 excess within 0.10 E0 of B+A/2^k at both
orders. Report L4 sensitivity. Failure rejects this finite-level model, not
the existence of a singular field. Separate construction freeze required.

## Exploratory split after seeing the q9 group shares

The dominant q9 contribution is the vertical component at the upper tangent.
Without changing gates, split this tube's score into (a) vertical tests with
nonzero polynomial trace at the height of the stock, **disjoint from the
actual prescribed flat** (last Z coefficient retained after the mask), (b)
vertical tests vanishing on that entire plane, and (c) tangential tests.
Report also the retained counts. For clarity distinguish a basis function
on the mathematical top plane from a physical surface trace on the round.
No conclusions about the fraction of reaction attributable to constraints.

## Separate restricted energy experiment, after R4 q9 inspection

The exploratory split gives 492 last-row vertical tests carrying about 67%
of the q9 indicator. This **post-selection** check does not alter R4 or any
input solution. Freeze before building their Gram matrix. All six existing
solutions, same masks, no moving any original coefficient. Select exactly
the retained vertical tests on the last Z row within the 2 mm top tube;
require supports disjoint from the open flat rectangle itself (not just
disjoint due to a bore). Reject the experiment if this check fails.

Assemble their dense Kzz on the nested rectangles of the native round, with
q6/q9 split at probe inset/height knots and exact planar polynomial products.
Check diagonal against R4 to relative 1e-5, scaled Cholesky, relative residual
<1e-8 and unchanged trace. Compute r^T Kzz^{-1} r / |D| with the **signed**
probe vector from R4. This predicts a work-equivalent reduction of reaction
magnitude under uniform travel D with only these amplitudes relaxed. Require
positive reduction at both orders and <1% change q6/q9. Report against the
archived L5 and L4 excesses; ask whether at least half the L5 excess can be
removed this way at both orders for every arm. Not a full re-equilibration,
not the new platen traction sum, not a continuum bound, singularity proof or
R1–R3 measurement. No stress claim. No second choice of probes on failure.
