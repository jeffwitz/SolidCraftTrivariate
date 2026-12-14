# Shared native history prefixes

A live NativeHistory with a fixed base, construction policy and deterministic
Source can share immutable bodies between branches. An edit at index k
retains states through the input of k. Missing inputs are reconstructed
from the nearest available predecessor or the source base. All subsequent
operations are replayed in order. Undo retains the recovered prefix too.
Only a successful transaction publishes recovered states. Invalid indices,
missing required source and rejected edits leave the history unchanged.

This is an in-memory optimization. A restored document can still require
a cold replay. Retained bodies cost memory until their last reference is
released. No persistent format, tolerance, map classification, admission
or independent pre-solve replay changes.

Run cargo test --profile iter --test s4_typed_history for 50 seeded poses
including rotations, translations and scale changes, rejected replacements,
branch sharing and comparison with warm histories. The optional diagnostic
cargo test --profile iter --test cap_plan_t2 history_prefix_cost -- --ignored --nocapture
checks identical results after cold and warm replacement at chain lengths
10, 20 and 50. Times are local diagnostics only.

## Future local gauge decisions

Associate each candidate with its supporting curves, adjacent parents,
trace correspondences and protected design landmarks. Differentiate normal
motion on smooth boundaries, both transverse components along sharp edges
and all components at fixed vertices. Include interface compatibility.
Keep the sparse local rows and their dependencies. A weighted null space
gives candidate velocities only. A sampled zero or small singular value
cannot authorize a finite move. Use exact curve restrictions or certified
reconstruction and check trace identity, coverage and map admissibility.
Invalidate affected rows whenever their inputs change. A change of rank or
topology requires a new local basis. This dependency cache is not implemented.

## Exploratory signed speed kernel

For an audited native atlas without embedded landmarks, run

```
python3 scripts/experiments/gauge_directions.py STUDY/feature.json
python3 scripts/experiments/gauge_scan.py STUDY 0 1 1/2 2 3/4 5/4 9/10 11/10
python3 -m unittest discover -s tests -p 'test_*gauge*.py'
```

The first command lists independent modes as parent, axis and sign triples.
The second probes one zero-based mode on the matching original study.
Only complete clamped unit Bezier directions can move. A partial interval
in a tangent coordinate on either an interface or a design boundary pins
that coordinate. Split analysis intervals on a moving axis are unsupported.

Use the [exact speed transformation](transverse-profile-cut.md#balanced-projection-turns-and-exact-local-speed-gauges)
with log speed x per axis. The endpoints stay fixed. Tangential trace
compatibility after axis permutation requires x_i = x_j, or x_i = -x_j
under reversal because 1-f_a(1-t) = f_(1/a)(t). Each row of J therefore
has at most two nonzeros. Compute ker J directly by signed graph traversal.
A pinned member or an inconsistent sign cycle fixes the entire component.
This also gives the kernel of J transpose J without forming normal equations.
The identities hold at finite speeds. No sampled rank threshold is needed.
The graph is independent of physical translation, rotation and uniform
scale. Tests compare 50 seeded graphs with dense rank and null residuals.

The scan transports the original interior sample points by the inverse map
and repeats the affine interpolation diagnostic on affected cells only.
The Q2 error under unit stress is not a computed stress peak. No mechanical
solve, persistent modification, storage budget check or general shape
Jacobian is implied. On the balanced crossing, none of the six alternative
speeds above improved the sampled worst affine error for mode zero. Stop
at diagnostics. Sliding span boundaries and changing interior controls are
different families and are not ruled out.

## Interior seam probe

For an audited study without embedded edges, move the interior controls
of a full C0 break toward the previous or next control plane by a signed
rational fraction strictly between -1 and 1. Clamped unit axes and positive
weights are required. The perimeter stays fixed. For two distinct parents
the temporary joined chart requires an aligned full-face interface, matching
degrees and tangent knots, and proportional homogeneous trace nets. The
first and second parents occupy opposite halves of the joined axis.

This tests a possible gauge, not a certified volume edit. All six exterior
control nets are unchanged up to homogeneous scaling. Interior injectivity,
storage limits and determinant positivity throughout are NOT certified.
Do not install these charts. No solver or persistent history is updated.

For each original cell use 27 interior points at local coordinates
0.01, 0.5 and 0.99. Compare the Q2 unit stress affine interpolation probe
both at unchanged parameters and after Newton inversion at fixed physical
locations across the selected cells. Require positive sampled determinants,
unique interior cell membership and inversion residual at most 1e-10 mm.
An incomplete comparison is a refusal. These are diagnostics only.

Balanced crossing reproduction with STUDY pointing to the existing study

```
p=scripts/experiments/interface_gauge.py
python3 "$p" "$STUDY" 309 2 1/2 -- 0 -1/100 1/100 -1/4 1/4 -3/4 3/4
python3 "$p" "$STUDY" 309 1 11206879/20000000 -- 0 -1/100 1/100 -1/4 1/4 -3/4 3/4
python3 "$p" --next-parent band/sweep/0 "$STUDY" 309 1 1/2 -- 0 -1/100 1/100 -1/4 1/4 -3/4 3/4
python3 -m unittest discover -s tests -p 'test_*gauge*.py'
```

The joined +3/4 trial failed inversion on two cells. The other joined trials
left the worst cell outside the support of the motion. Moving the internal
breaks traded a small local improvement for deterioration on neighboring
cells. No deployment recommended. Tests exercise 50 seeded transformed
box pairs and invalid steps, breaks and orientation.

## Sliding endpoints and field partitions

Two exploratory operations on an audited study are deliberately separate.

* On two exposed ruled skins a C0 control plane can move along the common
  ruling direction. Exact integer tests require constant weights per line
  and positive parallel differences before and after the move. Thus each
  transverse parameter still sweeps the same segment between fixed ends.
  Opposite faces stay fixed. Design subregion ownership, volume validity
  and storage are not certified. Never persist these trials.
* A field support boundary can move along the original curved geometry
  without changing any geometry controls. Transport a common break through
  full intervals in that coordinate, respecting permutations and reversal.
  Other directions can have partial interfaces. Reject conflicting cycles,
  embedded landmarks and incompatible layers. Use a matching original
  two-layer study. The local scan alone does not enforce neighboring traces.
  A production solve would need integration split at both original geometric
  knots and new field breaks, and renewed field admission.

For a spacing diagnostic, follow nine parameter lines per parent and maximize
the smallest relative subarc length across all paths. Estimate length with
64 and 128 chords. This screens candidates only. A repeated knot does not
create a short interval. Design contacts and trims must never be displaced
by such a heuristic. Compare the affine interpolation errors at the same
physical locations. No mechanical solve or volume norm is implied.

```
p=scripts/experiments
python3 $p/slide_trace.py "$STUDY" 309 1 11206879/20000000 --skins lo hi -- 0 -1/4 1/4 -1/2 1/2 -3/4 3/4
python3 $p/trace_spacing.py "$STUDY" 309 2
python3 $p/trace_component.py "$STUDY" 309 2 .5 .5625 .9 .95 .98 --grid .001 .01 .5 .99 .999
python3 $p/slide_trace.py "$STUDY" 309 2 1/2 1/2 9/10 19/20 49/50 --grid .0001 .5 .9999
python3 -m unittest discover -s tests -p 'test_*gauge*.py'
```

On the balanced crossing, skin steps -1/2 and ±3/4 failed inverse checks.
The first dense local grid landed on relocated breaks at .95 and .98
and was refused. The component stencil avoids exact breaks. Moving a field
break reduced sampled maxima but increased typical errors. Sampling closer
to the singular edge still exposed large errors. No production change.

## Combined spacing diagnostic

Run both decisions on the same original study. Test local ruled skin steps
from -8/32 through 8/32. Maximize the minimum relative chord on nine
sample lines subject to no increase in the largest sampled Jacobian
condition number. Independently estimate the common field break from the
original component with 128 chords. Cross these choices with the initial
settings and optional extra field breaks. Only the local parent changes
its chart. All other component errors are reused for the corresponding
field break. Re-invert the original physical stencil on the modified
parent, including points that switch cells. Refuse a trial on failed
inversion or ambiguous membership.

```
OPENBLAS_NUM_THREADS=1 python3 scripts/experiments/combined_spacing.py "$STUDY" 309 1 11206879/20000000 2 lo hi .95 .98
python3 -m unittest discover -s tests -p test_combined_spacing.py
```

The test exercises 50 transformed boxes and an invalid map. The diagnostic
reports maximum and median of per-cell sampled maxima, not a stress solution
or volume norm. The geometry criterion is sampled and does not authorize
a CAD edit. On the balanced crossing, combining the two choices retained
the median regression of the field-only trial. Keep both changes opt-in
for diagnostics only.
