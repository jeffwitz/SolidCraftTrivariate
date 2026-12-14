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
