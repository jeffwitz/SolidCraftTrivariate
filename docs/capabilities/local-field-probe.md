# Test-only local rational displacement probe

This diagnostic keeps the original trivariates, quadrature and scalar
coefficients. It reuses the shaft experiment's quotient evaluation and
the existing Rust elasticity assembler. No new public job or field mode.

## Admitted input

Use a replayable certified h0 study with the same model, job, cell order
and selective continuity as the reference. Choose an oriented direction
in a two-layer component with equal parameter halves. The existing
transport traverses full tangential intervals in that direction, even
when another direction has partial incidence. Reject embedded landmarks,
inconsistent orientations, partial transport and collapsed poles.

On the transported outer layer in local oriented coordinate t use
W = 1 + t² and rational nodal functions L_i W(t_i)/W(t). Elsewhere
W = 1. This is a candidate for a quarter arc parameterized by tangent
half-angle, not necessarily the geometry denominator on every chart.
It cannot guarantee affine completeness on cubic numerators.

W is between one and two, has zero incoming derivative at t=0 and
lies in Q2. The field stays nodal and preserves constants. At shared
nodes require identical denominator values exactly. This suffices for
Q2 traces on the common chart. Check denominator jets on every selected
C1 interface before imposing numerator continuity. Bounded parametric
derivatives preserve the existing simple-rail and sector integrability
bounds for the tested charts. No stress trace at a singularity is inferred.

## Reproduction

Set STUDY to the original balanced crossing study and OUT to a fresh
persistent directory. Keep rows and result together with the original
inputs. The test hook reads cell indices only from this external diagnostic.
Do not feed its result to a polynomial-only display reader.

```
mkdir -p "$OUT"
export SCT_STUDY="$STUDY" SCT_LAYER="$OUT/rows" SCT_OUTPUT="$OUT/result.json"
python3 scripts/experiments/local_weight_probe.py "$STUDY" 309 2 > "$SCT_LAYER"
python3 scripts/experiments/check_local_weight.py "$STUDY" 309 2 > "$OUT/affine.json"
cargo test --profile iter --lib local_weight_solve -- --ignored --nocapture
for e in .01 .001 .0001; do
  python3 scripts/experiments/check_local_weight.py "$STUDY" 309 2 --solution "$SCT_OUTPUT" --eps "$e" > "$OUT/vm$e.json"
done
python3 -m unittest discover -s tests -p test_local_weight_probe.py
```

The independent reader test covers 50 transformed cylindrical sectors,
affine fields, rigid rotations and invalid denominators. Each comparison
uses 27 points per cell at the specified local distance from the ends and
at the midpoint. The extrema are samples, not converged peak estimates.

## Disposition

Do not deploy. The balanced crossing diagnostic retained its continuity
pairs and converged, but the sampled peak moved to another simple rail
and grew again as the evaluation point approached that rail. A bounded
denominator controls the basis in parameter space. It does not force the
displacement derivative to vanish along the kernel of the geometric
Jacobian. The next local check is whether such a constraint preserves
affine modes, trace compatibility and the available approximation space.
Do not infer a material stress concentration from the sampled maximum.

## Exact transverse compatibility screen

Run after the solve above with SymPy installed.

```
python3 scripts/experiments/rail_compatibility.py "$STUDY/feature.json" "$SCT_OUTPUT" > "$OUT/rank.json"
python3 -m unittest discover -s tests -p test_rail_compatibility.py
```

This diagnostic trusts the paired result's cell domains and declared rails.
It matches complete Bezier spans by their reported endpoints and then works
on the original integer controls. The 50 generated checks include axis
permutations, translations and scale changes. Directions are inward.
For a rail with coordinate t assume a generically rank-two map and two
nonzero collinear transverse derivatives X_a = (P/Q) X_b in reduced form.
A bounded physical displacement gradient requires Q u_a = P u_b there.
Each transverse derivative trace is polynomial of degree at most two
when the field denominator and its transverse derivatives are constant
along t, as checked on the Q2 weight lattice. Coprimality implies
(u_a,u_b) = (P h,Q h). Thus at most max(0,3-max(deg P,deg Q))
scalar derivative modes survive per displacement component. This is a
necessary condition, not a sufficient bound at the rail endpoints.

The balanced crossing has a cubic ratio on the peak cell. Enforcing
the identity in the existing space there would suppress both derivatives,
including the response to a physical affine displacement along that
tangent. Avoid blanket constraints. Constant ratios admit a less
restrictive linear relation. Noncollinear transverse directions need
a full three-direction kernel analysis. Count cell incidences, not unique
physical edges. No solver changes or new accuracy claim.

## Experimental local derivative lifting

On a simple rail use coordinates (t,a,b) with a,b inward and zero on
the rail. Require X_a = P(t) X_b with exact polynomial P of degree at
most three and W = 1+(1-b)^2. For each rational nodal basis function N
add the following term using its uncorrected derivatives on the rail.

    a (1-2a) (1-a)^2 (1-b)^2 s(t) [P(t) N_b(t,0,0) - N_a(t,0,0)]

The term vanishes at all Q2 nodes, preserves constants, and changes only
the a derivative on the rail. In the core s=1 enforces the required
relation identically. On the first and last cells use t and 1-t to
avoid a trace jump into untreated neighbors. Those transition cells are
not protected along their whole rail. The two opposite transverse faces
see zero value and first derivatives. Require an exposed b=0 face,
matching endpoint ratios across aligned full longitudinal joins, one
rail per cell, no singular corners and no selected C1 pairs on this
chain. Do not apply to a support on the exposed face. The trial uses
the original full bottom support and top traction. No new unknowns.
Finite parameter derivatives preserve the simple-rail integration bound.
This does not restore all affine fields or prove pointwise stress accuracy.

Use the original probe's environment, with SCT_OUTPUT still pointing to
the unlifted study. Preserve the rows with the result as its basis metadata.
Only the dedicated reader evaluates these experimental solutions.

```
export SCT_RAILS="$OUT/lifts"
python3 scripts/experiments/rail_lift.py "$STUDY/feature.json" "$SCT_OUTPUT" 415 > "$SCT_RAILS"
SCT_OUTPUT="$OUT/lifted.json" cargo test --profile iter --lib local_weight_solve -- --ignored --nocapture
python3 scripts/experiments/check_rail_lift.py "$STUDY" "$SCT_OUTPUT" "$OUT/lifted.json" "$SCT_RAILS" > "$OUT/compare-lift.json"
python3 -m unittest discover -s tests -p test_rail_lift.py
```

The independent reader differentiates interpolated polynomials and uses
the original physical Jacobian. Compare the same 27 interior points per
cell at local endpoint offsets 0.01, 0.001, 0.0001 and 0.00001.
The 50 seeded identity tests vary axis permutations, reversals, scales
and nodal data. This remains a test-only probe.

## Automatic intersecting rail network

This experimental driver takes only a native history and a mechanical job.
Put feature.json and job.json in STUDY. OUT must be a new directory.
The Rust test harness exports a certified layout without solving, then
replays the history for assembly. No prior displacement or cell selection
is needed. Requires Cargo, Python, NumPy, SciPy and SymPy.

```
python3 scripts/experiments/solve_rail_network.py "$STUDY" "$OUT"
python3 -m unittest discover -s tests -p 'test_rail*.py'
```

Discovery follows exposed rails with a unique common inward axis in
two equal layers. It transports the field orientation through the
connected component. A cell can have one rail or a pair with a common
second transverse axis. Require full clamped Bezier spans at treated
rails, aligned end joins and matching trace contracts. Partial intervals
are allowed across the other tangent. The lifted flank must be exposed
and free of prescribed displacement. Refuse ambiguous branches, shared
flanks, incompatible coefficients, sign reversals not handled by the
join audit or an empty network. Check audit.json for untreated cell
indices. Isolated rails outside the selected layer retain the existing
basis. This is not a general singular map solver.

### Construction

Let b be the inward layer coordinate, a the other inward transverse
coordinate and t the increasing longitudinal coordinate. On each rail
the generator computes the exact homogeneous derivatives and solves

    X_b = X_a / P(t) + Q(t) X_t

for a nonvanishing polynomial P of degree at most three and affine Q.
The tangential term matters at corners. The generator rejects a
denominator root on the closed interval. For each original shape
function N form the residual R = N_a/P + Q N_t - N_b along the rail.
Extend it into the top parameter square with (1-a)^2 R. For two
intersecting rails add both extensions and subtract the product of the
two blending factors times their common corner residual. Their equality
is checked algebraically before conversion to floating point. Multiply
the resulting function by b(1-2b)(1-b)^2 and add it to N.

The increment vanishes at every nodal point. Its b derivative on the
rail is the residual. It preserves translations and vanishes with first
derivatives at the opposite layer. End traces require equal P and zero
Q at the join. For selected aligned C1 pairs require zero Q throughout
and compatible P derivatives under the certified tangent scales.
Check the increment and its physical gradient independently on the
joined faces. The Rust assembler applies the same functions to volume
and boundary terms. Existing integrability bounds still apply on the
admitted simple rails and sectors since the added parameter derivatives
are bounded. A necessary first derivative identity does not by itself
prove a bounded stress at a higher-order corner.

### Interpretation

The physical samples use the unchanged maps. The independent Python
reader evaluates the extension using complex-step differentiation.
stress-samples.json separates treated, other singular and remaining
cells, including peak locations and map conditioning. Offsets are local
parameter distances. These are engineering checks, not an accuracy or
convergence claim. Do not use a polynomial viewer for net.json.

Tests cover 50 generated four-chart networks with transformed coordinates,
permuted input ordering and randomized names, 50 oriented derivative
checks, and negative cases. These are not 50 mechanical solves.
The balanced crossing and a changed radius showed stabilization in the
sampled range. An earlier unbalanced partition still produced very high
peaks on poorly conditioned charts. Two retired trial histories failed
independent replay and were excluded. No default, integration tolerance
or persistent CAD format changed.

### Desktop default with the optional worker

Install from this checkout with `python3 scripts/install_rail_worker.py`
and Python NumPy, SciPy and SymPy. Reinstall after Rust changes.
This local experimental worker uses a single fixed entry in the compiled
Rust test harness. No Cargo invocation occurs at solve time.
Desktop Rust auto continuity at h0 with automatic quadrature and standard
feature.json/job.json inputs attempts enrichment by default when installed.
The preparation pass costs an extra replay. Inapplicable geometry or
support predicates return to selective polynomial continuity with the
reason in commands.json. Assembly and output audit failures stop the run.
Explicit C0, refined levels, diagnostic stiffness and tensor requests
retain their original paths. Set SCT_DESKTOP_RAILS=off to opt out.

Check result.json field_basis for experimental_rail_network.
Desktop export and jump evaluation use the stored local weights and lift
coefficients. The intermediate net.json is for the independent probe only.
Recompute existing studies to update results. Large peaks on poorly
conditioned partitions remain possible.
