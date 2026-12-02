# Generic NURBS edge treatments: phase 0

**2026-12-01 precedence:** the embedded-edge owner specification supersedes
the volume-partition strategy below. Continue under
[persistent parents](../decisions/2026-12-01-native-nurbs-parents.md) and
[embedded sharp edges](../decisions/2026-12-01-embedded-sharp-edges.md).
Offsets, metric contact calculations and their exactness contracts remain
reusable. New treatments must not persist Bezier child partitions. The
implementation was integrated into `main` from
`codex/nurbs-curved-edge-treatments` at `5d088b4` on 2026-12-02. This document
is retained as a historical plan; its volumetric proposal below is not the
active construction contract.

Base: cea5fd6. Integration target: main. Owner approval authorizes the
mixed arithmetic architecture. Review of `154bddf` authorizes phases 1 and 2
(offset approximation/validity, corpus, NURBS lineage, classification and frozen
API entry point). Phases 3 onward remain unapproved. The volumetric proposal
below is a design for review, not an implemented or admitted capability.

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

## Volumetric proposal — not authorized for implementation

### Recipe replay and class V

A treatment appends an operation with its own persistent operation ID to the
source recipe. Replay begins with the source sketch, not the preceding edited
control net. This bounds repeated rounding and preserves source entity IDs.
Class V requires an orthogonal extrusion and a crease between two consecutive
lateral entities. Compute the two material-side offsets using the curve
operator, isolate their intersection as the candidate blend center, and
isolate the contact parameters. Select rational parameters inside certified
intervals; restrict the source curves exactly at these parameters. Construct
a quadratic conic through both endpoints with its middle control at the exact
intersection of the endpoint tangent lines. This gives exact G1 tangency when
that intersection is finite and weights are positive. Select the weight by
approximation, then certify distance to the ideal circle over the complete
arc. Parallel tangents, unresolved contacts and excessive error are refusals,
not permission to insert an arbitrary conic.

For a chamfer, isolate contacts at the requested chord setbacks from the
corner (the contract's distance convention), restrict exactly, and connect
with a segment. Re-plan the edited section with entity provenance. Existing
entities retain IDs; the inserted entity belongs to the treatment operation.
Do not extend a V treatment across an additional entity in this campaign.

### Classes C/F: ring, layers and swept normal template

In the sketch frame let c(s) be the selected profile chain, o(s) its certified
offset at setback d, z0 the cap/floor elevation, and h the band height. The
material determines the offset side. Build a ring between c and o with a
common source-parameter partition. The interior planner receives the other
loops and o as an imposed boundary; it must not move or resample this boundary.
For F, the floor layer also receives c and o as imposed interface curves.
Split the extrusion at z0 +/- h. Extrude the ring/interior normally away from
the band. Inside the band sweep a pure two-dimensional normal template:

    X(s,u,v) = c(s) + a(u,v)/d * (o(s)-c(s)) + (z0 +/- b(u,v))*e.

The template is extracted from `treat_orthogonal_prism_corner`: retained
quarter-disc geometry for a convex fillet, added complement for a concave
floor blend, and a triangular cut for a chamfer. Its internal sides must have
the same affine parameterizations as their neighbors. The formula is exact
on the stored rational c, o and template; it is not a proof of rolling-ball
accuracy. That accuracy requires a template bound plus the offset/join/storage
bounds and 0 <= a/d <= 1 throughout. Every span receives a geometric-validity
proof required by D4. Boundary singularities, including collapsed parameter
faces used by the corner construction, are recorded and may be admitted when
the physical map remains injective and material coverage is exact. Do not
require a strictly positive Jacobian on the whole closed parameter domain or
limit admissible singularities to contact rails. IGA qualification is
deferred.

Build each common trace once: ring/band, band/interior, ring/interior, floor
layers, and consecutive curve spans. Copy the same controls, knots and
orientation maps to both owners. If the interior planner cannot interpolate
that parameterized trace exactly, refuse `SectionPlannerRefused`. A matching
geometric locus alone does not establish conformity. Audit the entire replayed
complex before returning Accepted; no model mutation occurs before that gate.

### Junction contract

| Kind | Situation | Planned phase and rule |
|---|---|---|
| J0 | Certified tangent continuation | 4a: reconcile endpoints once within the joining budget; preserve parameter correspondence |
| J1 | Open chain ends on an untreated lateral face | 4b straight/straight: exact trapezoidal (s,a) domain; 4c curved: certified endpoint construction |
| J2 | Convex profile vertex inside chain, vertical crease untreated | 4b straight/straight: bisector-plane miter and trapezoidal domain; 4c curved: certified junction |
| J3 | Reentrant profile vertex inside chain | Refused; propose treating the vertical crease first with a larger radius |
| J4 | Vertical crease and cap/floor chain in one request | Refused; order vertical edit, replay, then chain treatment |
| Pole | Offset span collapses to a point at exact limiting radius | 4c only: exact equality and a qualified degenerate-map certificate; otherwise refuse |

Never tilt ruling generators near a vertex to make an endpoint meet. Outside
the corner neighborhood of radius r the normal section must equal the normal
template within the certified error; inside it, J1/J2 use the explicit miter
or termination construction, not an O(r) deformation disguised as APPROX.

### Frozen entry point and refusals

`edge_ops::treat_edges(EdgeTreatmentRequest) -> EdgeTreatmentOutcome` is the
single new entry point. Phase 2 validates the native operand, complete
provenance, selection and class; construction remains explicitly refused
until a later phase qualifies it. It must not silently call a frozen legacy
or host treatment. `classify_request` exposes the preflight separately.
Add `LineageUnavailable` to `RefusalCode` for absent or incomplete lineage.

| Offset-layer failure | Public refusal |
|---|---|
| Invalid controls/weights/domain, degenerate speed, non-planar source | OffsetNotCertifiable (retain precise layer reason) |
| No polynomial square and no successful approximation | OffsetNotCertifiable |
| Positivity or approximation budget unresolved | CertificateIndeterminate or OffsetNotCertifiable, according to the failed certificate |
| Stored coefficient overflow / checked arithmetic overflow | ArithmeticOverflow |
| Certified local size violation | SizeExceedsLocalLimit |
| Global interference certified or clearance unresolved | InteractionWithFeature (distinguish collision from unresolved clearance in details) |
| Missing entity/operation lineage | LineageUnavailable |

The measured value, interval, threshold and source entity accompany the refusal
when available. The original operand is returned unchanged. No choice depends
on the text of an error. A local offset certificate never implies an admissible
solid or accepted treatment request.

### Degree and representation budgets

The current exact offset primitive accepts source degree 1..12 and reduced
output degree up to 35. These are algebraic-layer budgets, not planner budgets.
`nurbs_curve::extract_bezier` currently accepts degrees 1..3. The paired-strip
extruder additionally requires compatible weights/common rational x-map and
monotonicity. Neither admits arbitrary offset output just because it has degree
<= 3. The general ring/interior planner contract is still to be qualified.

Before a volume is built, check each consumer's full contract, including degree,
weights, imposed traces and provenance. An offset above the consumer budget is
reduced only through an independent certified degree-reduction operator that
preserves imposed traces and fits the remaining error budget. That operator
is not implemented. Until it is, return `SectionPlannerRefused` with source,
offset and consumer degree limits. Subdivision alone does not lower degree.
The rational sweep can raise transverse degrees through multiplication: compute
its actual tensor degrees before construction and refuse if downstream audits
or exporters cannot represent them. Never truncate controls or silently use a
polyline to bypass the limit.

### Planned files and qualification by phase

| Phase | Proposed functions/files | Independent oracle and exit gate |
|---|---|---|
| 3 V | `edge_ops/section_edit.rs`: isolate contacts, restrict entities, create conic/segment; recipe replay adapter | High-precision contact solve and section area difference times extrusion height; exact shared traces, lineage and closed shell |
| 4a C/F J0 | `edge_ops/normal_template.rs`, `edge_ops/band.rs`: normal template, ring and layer assembly | Chain integral of removed/added section area with signed curvature correction; analytic line/circle limits |
| 4b J1/J2 straight | `edge_ops/junction.rs`: exact trapezoidal domains and miter faces | Closed-form cut-prism volumes and actual normal-section identity away from vertices |
| 4c curved/pole | Same junction module with certified boundaries and singular-set records | Bounded surface deviation, independent high-precision geometric oracle, no-fold/injectivity and coverage proof; record boundary singularities; IGA unresolved/deferred |
| 5 regenerated bracket | Recipe v2 with explicit operation/entity lineage; delete demonstrators only after parity | Replay scenarios below, provenance retention, independent STEP readback |
| 6 plugin | Frozen request adapter, recipe append, atomic timeline replace | Preview/apply equality, refused operation atomicity, undo/redo and save/reopen; explicit host-only fallback |

For C/F J0 the volume oracle is integral A*(1-kappa(s)*a_bar) ds. For a fillet,
A=r^2*(1-pi/4) and a_bar=r*(10-3*pi)/(3*(4-pi)); for a chamfer,
A=d1*d2/2 and a_bar=d1/3, with orientation/material signs declared. The normal
map must be injective on the admitted band before this formula is applicable.
For every phase require zero untyped errors/panics/partial edits, zero broken
shared traces, and no bound exceedance. Volume discrepancy must be <= treated
area times certified geometric error plus an explicit quadrature enclosure;
if that boundary-error estimate cannot be justified for a junction, use a
conservative certified swept-shell volume enclosure instead. Copies include
two translations, axis permutations, 90-degree rotations, sign changes and
scales 2 and 1/2 (exact where representable, bounded otherwise). OCCT/FreeCAD
STEP readback must be one valid closed solid with matching bounded volume when
the tool is available; absence is reported as missing qualification.

Before removing frozen bracket paths, reproduce the 4 mm chamfer, 2 mm fillet,
0.25 mm end-face treatments, successive chamfers, interior circular return,
bore-mouth selections and `tests/regressions/bracket_top_rails/` cases through
the regenerated recipe. Record each selection/size and expected success or
contractual refusal rather than treating every desktop log as a success.
Approximate parity uses the combined old/new certified error budget; an old
uncertified result is only a diagnostic comparator, not an exact oracle.

## Scientific references

Maekawa, An overview of offset curves and surfaces, CAD 31(3), 1999,
165–173, DOI 10.1016/S0010-4485(99)00013-5, distinguishes rational exact
offsets, approximation and self-intersection handling. These are separate
gates in this plan. https://doi.org/10.1016/S0010-4485(99)00013-5

Elber, Lee and Kim, Comparing offset curve approximation methods, IEEE
CG&A 17(3), 1997, 62–71, DOI 10.1109/38.586019, informs candidate selection.
Approximation quality observed in that comparison does not supply our
whole-span admission certificate. https://doi.org/10.1109/38.586019


## Implemented approximation bound (phase 1, not a volume approval)

The initial approximation primitive uses linear rational Bezier spans, with
positive constant weights. Let `H = P' W - P W'`, `S = H dot H`, and
`N = R(H)/sqrt(S)`. On each accepted parameter interval, exact Bernstein
hulls establish `W > 0` and `S > 0`. Componentwise upper bounds follow from

```
c'' = (H' W - 2 H W') / W^3
N'' = R(H'') / sqrt(S)
      - R(H') S' / S^(3/2)
      - R(H) S'' / (2 S^(3/2))
      + 3 R(H) (S')^2 / (4 S^(5/2)).
```

Taking absolute values term by term gives `Mx` and `My` for the two
components of `(c + d N)''`. Linear interpolation on an interval of width
`dt` has Euclidean error at most `(Mx + My) dt^2 / 8`. The maximum endpoint
L1 enclosure/quantization error is added. All ranges and square-root bounds
are outward rational bounds. The reported bound is rounded upward to the
storage quantum and checked again against the requested tolerance.
Derivative polynomial nets are prepared once and subdivided exactly; this
changes evaluation cost, not the certificate. A midpoint is rounded once and
shared by the two child spans.

This establishes a positional bound over each complete interval. It does
not establish tangent matching, local offset injectivity, or compatibility
with a volumetric sweep. The piecewise-linear result therefore cannot yet be
used as a qualified J0 treatment chain. Additional tangent-preserving
approximation or explicit junction qualification is required before phase 4.
The current approximation refusal enum also needs a structured failed-domain
and best-bound payload before phase-1 acceptance can be declared complete.
