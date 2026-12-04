# Embedded-edge preparation qualification

This checkpoint records native preparation and validates the generated and
named source classes independently of the later public chamfer/fillet
operations. Coordinated axial preparation now passes the strict 30/30 named
gate; the earlier 12 pocket refusals remain archived. The checks exercise
persistent trivariate NURBS parents and temporary conforming extraction,
not only planar templates.

## Wide reentrant fans (in `main` since `20ab20a`)

A collar fan wider than a half turn may have no existing ray that divides
it into two convex folded cells. The branch adds two exact stages after the
historical collar, which keeps its output where it succeeds: a new dividing
ray inside the strict feasible cone with one moved internal junction, then a
free collar (`free_collar.rs`) with parallelogram fold cells and a strictly
convex quadrangulation of the transition region, without new points. Outer
edges, outer vertices and the material boundary are unchanged; the template
certificate is unchanged and its method string names the stage used. On the
generality corpus, 24 of 24 bodies prepare instead of 15. The contract of
`an_unrepresented_dividing_ray_is_not_silently_admitted` now requires such a
fan to be admitted with a certificate that names the stage used. The free
collar respects the requested clearance fraction (fold scales `c, c/2, ...`)
and reports the scale it chose (`TemplateCertificate::fold_scale`). Parents
outside the prepared columns must be byte-identical or exact basis
enrichments with the same map. See
[the collar note](../blockers/2026-12-04-collar-wide-reentrant-fans.md)
and [the resumption guide](../plans/2026-12-04-hard-problems-handoff.md).

## Reproducible checks

```sh
CARGO_PROFILE_RELEASE_OPT_LEVEL=1 cargo test --offline --release --test embedded_edge_preparation -- --nocapture
python tests/references/embedded_preparation_step.py build/embedded-edge-preparation/step
python tests/references/embedded_edge_templates.py docs/cad/embedded-edge-census/census.json build/embedded-edge-census/models docs/cad/embedded-edge-census/template-assessment.json
python tests/references/embedded_edge_sequential.py docs/cad/embedded-edge-census/census.json build/embedded-edge-census/models docs/cad/embedded-edge-census/sequential-assessment.json
```

The STEP check requires the optional `cadquery-ocp` package. It does not
participate in native admission. Source-model generation and the exact census
command are documented in [embedded-edge-census.md](embedded-edge-census.md).

The Rust suite has seven tests. For every admitted source it checks unchanged
source data, unchanged persistent parents outside affected source columns,
complete original
design-edge identity, inherited boundary lineages, an empty declared singular
set, strict stored-cell certificates, a single closed boundary and an unchanged
body after temporary extraction. An independent Gauss integrator reads the
stored rational control nets directly; plate references use analytic outer
area, bore radius, extrusion height and the requested rigid/scaling transform.
It does not use a production volume report or the preparation constructor.

## Current observed results

Before axial coordination, the final dyadic placement passed all seven tests
with the named cases still treated as an inventory
(`build/embedded-edge-preparation/qualification-dyadic-opt1.log`, 209.85 s).
The strengthened strict named test subsequently passes 30/30 in 63.89 s
(`build/embedded-edge-preparation/named-axial-qualification.log`):

| Witness | Observed result |
| --- | --- |
| Historical generated multiblock plate sources | **50 accepted / 50 required** |
| Named sources with coordinated axial preparation | **30 accepted / 30 required** |
| Archived named inventory before axial coordination | **18 accepted / 30; 12 explicitly refused** |
| Square T2 under six rigid/scaled placements | Five logical parents and four embedded design edges in every pose |
| Original storage counterexamples 02 and 05 | Accepted with the final exact internal allocation |
| Invalid diamond preparation parameter | Atomic refusal with unchanged source |
| Local exact fan reference | 216 / 216 |
| Complete planar sequential reference, both vertex orders | 182 / 182 |

The largest source/prepared volume difference among the generated 50 is
`1.1059455573558807e-08 mm^3`. The largest stored homogeneous weight is
`376078073856`; the largest absolute stored coefficient is
`29055453757440`. The test's numerical tolerance remains
`2e-8 + 2e-11 * abs(source_volume)` mm^3. These are integration checks;
the native geometric certificate and i64 storage checks are separate gates.

The historical **12 named refusals did not qualify pockets**. All six
blind-pocket variants and all six two-bore-plus-pocket variants failed with
`Assembly("prepared exterior face does not exactly cover source design material")`.
That archived named run was an inventory: it required the named perforated
plate, convex triangle/pentagon and reentrant L/U sources, and recorded the
remaining admissions/refusals. The archived
`named-pre-axial-18-of-30.json` preserves that state. The strengthened
`all_thirty_named_sources_prepare_without_refusals` test now requires all 30
named sources, including the 12 pocket sources; it rejects every refusal.
All 30 now pass, with a largest independently integrated source/prepared
volume difference of `1.8917489796876907e-10 mm^3`. The retained positive
report is `named-axial-30-of-30.json`; it does not replace the historical
negative report.

The outer NURBS-circle named source has no sharp vertical design edge.
Its successful identity preparation does not establish a curved-edge edit.

## Preserved failed gates and exact-storage changes

`docs/cad/embedded-edge-preparation/` retains:

- `seed02-original-storage.json`: the original rational collar allocation
  exceeds i64 in a primitive cell before NURBS parent fusion;
- `seed05-ceil-storage.json`: integer upper factors alone still leave two
  internal ray-intersection denominators whose common homogeneous gauge
  exceeds i64;
- `native-ceil-41-of-50.json`: the intermediate **failed** 41/50 native gate,
  including all nine refused source IDs;
- `native-dyadic-50-of-50.json`: the complete final generated-source gate;
- `named-pre-axial-18-of-30.json`: historical named results, including the 12 refusals;
- `named-axial-30-of-30.json`: the subsequent strict named gate, with all 30 accepted.

The final allocation keeps every source boundary, source vertex and folded
pair vertex exact. Only other internal junctions move, along their existing
internal segments, to ordered dyadic parameters. Strict convexity and exact
oriented boundary cancellation are rechecked on the final cells. This changes
the internal partition but neither approximates the material boundary nor
relaxes the storage bound. The design and proof are in
[the template note](../plans/2026-12-01-embedded-edge-templates.md).

## Independent column-preservation oracle

Coordinated axial preparation may need to replace a support cell below a
pocket even though that cell contains no sharp vertical design edge itself.
Its upper cap must match the prepared partition above it. This coordination
preserves traces during preparation, before parent fusion; it is never a
propagation rule for a later edge treatment.

The strengthened oracle starts from the original census's V owners and closes
that set through equal complete source caps. It reads source control nets
directly, converts their Cartesian points to `BigRational`, and admits only
constant-weight trilinear translation prisms in this corpus. Equality of the
four cap corners therefore identifies an entire bilinear cap. A normalized
exact extrusion direction additionally excludes a turn between layers while
allowing different layer heights and reversed parameter directions.

No planner output IDs, generated names, source-owner envelopes or declared
affected sets enter this independent closure. Every original parent outside
these geometrically connected columns must remain byte-identical. Every
source parent carrying `pocket_floor` must also remain byte-identical, even
if another condition could place it inside an allowed column. The report
records the original V-owner count, additional column-support count, preserved
outside-column count and preserved pocket-floor-parent count. The original
design-edge identity check remains unchanged, so a support cannot create a
new semantic design edge merely by being prepared.

Each of the six blind-pocket placements retains its one floor parent and
needs no additional source owner beyond its eight original V owners. Each
of the six two-bore-plus-pocket placements has 46 original V owners and six
additional geometrically connected support cells; all ten parents outside
those columns, including both floor parents, remain byte-identical. These
counts are derived from the source geometry by the test, not copied from the
planner's declared affected set.

## STEP scope

`embedded_preparation_step.py` rereads the exported source and prepared STEP
three times each. It verifies raw directed edge uses before import, raw STEP
poles/weights against native control data, one valid closed solid, opposite
imported edge uses, independent Gauss/Kronrod volumes, analytic material probes
around the unchanged through bore, and bounds from the imported surfaces. SHA-256
hashes identify the actual exported STEP files in its report.

For the final dyadic preparation, all six readbacks pass; the maximum analytic
volume error is `1.0913936421275139e-11 mm^3`. The retained report is
`docs/cad/embedded-edge-preparation/preparation-step-oracle.json`.

Preparation preserves the source material. The later public-operation STEP
oracle uses separate files and separate analytic chamfer/fillet volume changes;
these preparation checks do not claim those editing obligations are satisfied.

## Independent public-operation STEP witness

Generate the named perforated-plate workflow from
`tests/embedded_edge_operations.rs`, then run:

```sh
python tests/references/embedded_operations_step.py build/embedded-edge-operations/named-perforated-plate
```

This separate oracle reads five actual exported states: prepared sharp body,
one asymmetric chamfer, two subsequent fillets, then replacement of the first
chamfer by a fillet. It recomputes losses from the requested measurements and
the source recipe; it never consumes the expected-volume/report intervals.
It also verifies the source bore's exact circle polynomial identity directly
from its rational quadratic controls. The source formula is
`(40*40 - pi*5*5)*12`; a chamfer removes `12*a*b/2`, and a convex quarter-circle
fillet removes `12*r*r*(1-pi/4)`. Replacing an edit replaces its area loss.

On the final dyadic preparation, **15/15 readbacks** (five states, three
repetitions) pass. The largest analytic volume error is
`2.9103830456733704e-11 mm^3`, below the unchanged `1e-6 mm^3` STEP gate.
The report `public-operations-step-oracle.json` identifies all STEP, envelope
and raw-view files by SHA-256. Checks include native-view versus raw STEP
poles/weights, raw and imported opposite edge uses, one valid closed solid,
unchanged bounds, the through-bore probes, and requested chamfer/fillet
material probes close to both terminal planes. These are witnesses for this
named public workflow, not a qualification of arbitrary curved edges.

The ordinary adaptive `BRepGProp.VolumeProperties_s` integrator is inadequate
on these fillet faces despite optimistic error estimates. At the first fillet
state, requests `1e-10`, `1e-12`, `1e-14` leave errors approximately
`1.34e-2`, `2.01e-3`, `2.96e-4 mm^3`. This failed convergence check and all nine
diagnostic values (three states, three requests) remain in the report.

The qualifying independent integral instead applies tensor Gauss quadrature
of orders 24 and 40 to the **imported STEP surfaces and face orientations**,
using the divergence formula for signed volume. Before integration, it checks
each imported trimming wire: exactly one wire, straight isoparametric pcurves
on the four support limits, and single interval coverage of each side within
the `1e-10` UV import tolerance. This is a floating-point readback check,
distinct from the native exact certificates. Other pcurve classes are refused
by this oracle. This prevents integrating a support rectangle larger than the
actual trimmed face. The two orders and converged OCCT Gauss/Kronrod result
must agree within the unchanged `2e-8 mm^3` quadrature gate. No STEP healing,
native storage-limit relaxation or analytic-volume tolerance increase is used.
