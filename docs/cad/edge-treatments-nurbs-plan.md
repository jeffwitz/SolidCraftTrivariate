# Generic NURBS edge treatments: phase 0

Base: cea5fd6. Integration target: main. Owner approval authorizes the
mixed arithmetic architecture and Luna phase-0/offset foundation work.
Volume construction awaits review of this plan.

## Representation and arithmetic

Keep positive-weight NURBS and the current homogeneous integer storage.
Double precision may propose a construction. Quantization and certification
operate on the stored coefficients. num-bigint and num-rational provide
wide exact intermediate arithmetic when interval filters cannot decide.
Use outward enclosures at each elementary operation, including conversions.
QUANTUM is 1e-6 mm. Relative weight rounding is at most 2^-30.
The prospective homogeneous storage bound is 2^62; coefficients fitting
exactly remain exact. A grid encoder must choose a common gauge and bound
the resulting Euclidean control and weight errors jointly; independently
rounding homogeneous coordinates does not establish QUANTUM.

For positive normalized blending weights, let control displacements be
bounded by delta and relative weight errors by eta < 1. At fixed parameter,
the perturbed denominator lies between (1-eta) and (1+eta) times the old
one. The sum of absolute changes of normalized blending weights is at most
2 eta/(1-eta). Subtract any one control point before applying this bound.
The positional error is therefore bounded by delta + 2 eta D/(1-eta),
where D bounds the control polygon diameter. Apply on each certified span.
This establishes a conservative bound, not a storage encoder implementation.

Shared traces and knot vectors are generated and quantized once and copied
with explicit orientation maps. Exact identity checks remain mandatory.
Coincidences inferred from approximate constructions require certified
bounds and provenance. Axis permutations and sign changes are exact when
representable. Power-of-two scaling is exact only without rounding or overflow.
Total construction, joining, and storage error must remain below APPROX.

## Dependency order and ownership

1. Phase 0: this plan, inventory and explicit offset API. Coordinator owns
   Cargo, module registration, STATUS, merges and shared public types.
2. Phase 1: Luna offset owns src/edge_ops/offset.rs. No geometry-family or
   curve-type dispatch in volume construction. Rational normal detection
   tests Hx^2+Hy^2 as a polynomial square over Q and certifies its sign.
   Approximate output preserves source parameter intervals and reports a
   whole-span error bound. Degree/subdivision budgets yield typed refusals.
3. Independent Luna oracle owns seeded corpus and high-precision evaluator.
   Dense evaluation checks bounds but never serves as a certificate.
4. Luna inventory audits NURBS lineage, planners and relevant branches.
   Phase 2 extends provenance and V/C/F/X classification after review.
5. Later approved phases: V section edits, C/F closed chains, straight
   junctions, curved junctions/poles, regenerated bracket, plugin and coverage.

## Frozen demonstrators

selected_cap_sweep, end_profile_sleeve and host face grouping remain desktop
demonstrators. No new functionality is added to them in this campaign.
Replace them only after recipe-driven regression scenarios pass. Remove
fixture gates and error-text dispatch when the generic path covers them.
The excluded near-circle prototype remains historical evidence.

## Phase-1 corpus and gate

Seeded rationally parameterized circles (including asymmetric weights),
Pythagorean lines and PH curves; general rational cubic/quintic spans;
legacy bracket arc; knot insertion, degree elevation, Mobius parameter
changes, reversal, translations, axis changes and rational scaling.
Every returned span retains its original parameter subinterval. Compare
exact cases in rational arithmetic and general cases using an independent
50-digit evaluator. Report unsupported cases explicitly.
Local validity uses signed curvature and the material-selected side.
Global intersections and loop interference require a separate enclosure
stage; a certified local offset alone does not admit a solid.
Zero bound violations, panics or partial changes. Preserve the failed
case before changing implementation. Focused local checks per commit;
full corpus/check only at phase gates. CI stays manual.

## Subsequent decisions

Surface declarations are retained as provenance with deviation certificates.
Their use for host analytic export awaits phase-6 approval. Regeneration
may repartition and must report design volumes/spans before and after;
quantization errors retain a lineage budget across recipe replay.

## Scientific references

Maekawa, An overview of offset curves and surfaces, CAD 31(3), 1999,
165–173, DOI 10.1016/S0010-4485(99)00013-5, distinguishes rational exact
offsets, approximation and self-intersection handling. These are separate
gates in this plan. https://doi.org/10.1016/S0010-4485(99)00013-5

Elber, Lee and Kim, Comparing offset curve approximation methods, IEEE
CG&A 17(3), 1997, 62–71, DOI 10.1109/38.586019, informs candidate selection.
Approximation quality observed in that comparison does not supply our
whole-span admission certificate. https://doi.org/10.1109/38.586019
