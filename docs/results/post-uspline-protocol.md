# Claim protocol · offline extraction from mixed cuts

Freeze before timing. Source constructor b1bdd4616157dff8265ad06386f2409922980af8.
Question: can an independent cubic spline net carry the *existing maps*
after the two operations, without an embedded reference evaluator? How
long does this postprocess take on this machine? No real-time threshold,
global coverage, solver or stress claim.

* Development cases: feature.json from crossed-localization/inputs.zip
  (archive SHA256 da03a4d5744582772ce3d211a8450df531a032bc895a7ec40c1e68ff9e5888bc).
  Discard body, use the first edit alone and both edits. Also use the
  existing mixed_sweep generator (50 diamond pairs, plain and rounded,
  and the two rotated equal-cylinder examples). Reuse its Green,
  analytic overlap and round-loss checks unchanged.
* Reserve ten further diamond pairs (plain and rounded), same fixture,
  first ten steps of the existing LCG starting at 0xc451c9ea,
  scale 1+i%3, rotate on even i, shift 29-7i for i=0..9.
  Run only after committing the implementation. Preserve any failures.
* Budget 4096 derived elements per body. Require full trace agreement in
  homogeneous coordinates, positive weights, nonnegative extraction with
  unit row sums, exact recovery of every derived Bernstein coefficient,
  correct declared derivatives on the basis itself and an independent
  rational point check against each original cell. Check that the input
  is unchanged. Record C0, C1 and C2 face counts separately. A C0-only
  result is not evidence for a smooth conversion. A single obstruction
  refutes unconditional conversion. Passing a finite set cannot prove it.
* Release build, single process, sequential, monotonic wall clock.
  For each history prefix run once for warmup then five times. Record all
  five, median and range, machine and revision. Separate operation replay
  (including its original local basis), temporary mesh and homogeneous
  preparation, extraction and validation. Include world net conversion
  and internal checks in the postprocess. Exclude JSON parsing, I/O,
  independent oracle and compilation. Time the entire postprocess
  directly. Report counts and support, without timing conclusions for
  other inputs or machines. No tuning on held-out results.
