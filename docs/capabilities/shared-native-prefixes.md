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
