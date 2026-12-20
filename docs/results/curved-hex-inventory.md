# Can the native maps be reused as curved hexahedra?

**Claim, local inventory only.** [Freeze `20d9b6bc`](curved-hex-inventory-protocol.md) ·
[implementation `bb3df816` and replay](../../scripts/experiments/curved_hex_inventory/README.md) ·
[handoff contract](../capabilities/curved-hex-analysis.md). Kernel `ee959e6a`.
No geometry edit, meshed body, mechanical solve or default change.

## Decision

Do not start by tying displacement derivatives or by blindly subdividing all
parents. At the illustrative unit-cube target κ₂ ≤ 50 we can prove a local
plan on **735 of 990** analysis spans. The selected plans disagree on **253**
shared faces. **36 regular** maps have an exact corner obstruction to *any*
positive diagonal rescaling. They need a change of map or a different metric,
not simply more subintervals along their existing axes. This does not imply
that 36 cavities must change topology. Nor are 735 elements ready to solve.

![Projected cell centres, not surfaces](curved-hex-inventory/centres.png)

### Complete crossing

`Ouverture-chanfrein-025.sc`, companion `5d015001…`, through and blind spline
removals, perimeter R2, full lateral entry bevel 0.25 × 0.25 mm. Replayed all
three edits. 115 parents → 990 analysis spans, 890 regular, 96 simple-edge,
4 sector. All source domains equal the requested restrictions here. Counts
are **spans**, not material volume, cost, error fractions or original parents.

| κ target | Proven as is | Proven after split | Angle obstruction | Other budget obstruction | Nonregular | Indeterminate | Conflicting pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
|20|332|351|38|82|100|87|296|
|50|515|220|36|65|100|54|253|
|100|596|153|36|55|100|50|184|

At 50 the successful local proposals alone would generate 2,569 children
(including unchanged cells). Of 2,190 pairs, 1,205 agree in both tangential
counts, 253 conflict, 367 have just one proposal and 365 have none. The
1,560 exterior fragments map to 626 native regions: `2×2190+1560=6×990`.
The 255 spans without a proposal form face-connected groups of 251, 3 and 1.
A group is not an instruction to erase all internal faces, let alone to rebuild
the entire component as a single block. Trace compatibility, metric size,
material and BC constraints still have to be solved. Conflicts count first
choices, **not** a proof that no coordinated choices exist.

[Summary](curved-hex-inventory/feature/summary.json) · [every cell](curved-hex-inventory/feature/cells.jsonl) ·
[paired faces](curved-hex-inventory/feature/links.jsonl) · [pair states](curved-hex-inventory/feature/status.jsonl) ·
[region lineage](curved-hex-inventory/feature/boundary.jsonl) · [groups](curved-hex-inventory/feature/groups.jsonl).

### Reserved replay

[Earlier companion `64a38bb0…`](curved-hex-inventory/before/summary.json),
same two removals and perimeter round **before** the entry bevel. Native replay
reproduced both edits. 86 parents, 622 spans (526 regular, 92 simple-edge,
4 sector), 1,258 pairs and 1,216 outer fragments on 535 regions. No wider
sources. The implementation was committed before this replay. This is a
related revision, not an unseen shape family or a causal bevel ablation.

| κ target | Proven as is | Proven after split | Angle obstruction | Other budget obstruction | Nonregular | Indeterminate | Conflicting pairs |
|---:|---:|---:|---:|---:|---:|---:|---:|
|20|209|207|26|48|96|36|172|
|50|327|122|26|34|96|17|128|
|100|375|82|26|27|96|16|86|

The angle and conformity problems are already present without the bevel.
[Full reserved ledger](curved-hex-inventory/before/).

## Why two different repairs are needed

Both [historical fitted witnesses](opening-bevel-fit/distortion.json) are on
**regular** native spans. The 4×4 face checks on the two sides of each original
physical station reproduce the archived local conditions to within 1.53e−8
relative. The inventory never uses these stations to choose a plan.

* `679`, `band/sweep/53`, rational q8: a corner gives κ₂² ≥ 203084521202
  under every positive diagonal rescaling. Reorient an internal separator or
  reparameterize the cavity while preserving its material boundary.
* `941`, `sweep/55`, polynomial Q2: κ₂² ≥ 965540500223559215625/17179869184
  somewhere for every budgeted plan. This **does not** exclude other graded
  splits. Check speed variation and redistribute interior parameter lines.

These are witnesses to poor unit-cell conditioning, not proofs of the cause
of the profile errors. [Earlier fixed-face repair](material-sites.md) did not
fix the profiles. [Strong jet constraints](full-jet-crossing.md) did not either.

## Proof and limitations

Write the restricted map as F=P/W with positive Bernstein weights. Use the
mean A of the eight corner Jacobians as a preconditioner, B=A⁻¹. A singular
mean yields no upper proof. Let D=diag(1/n) and E=BJ−I. In each projected row,

    (BJ)ik = (∂k(BP)i − (BF)i ∂k W) / W.

The numerator is a convex combination of derivative control differences
multiplied by degree, evaluated with the **same** scalar (BF)i. Bound that
scalar by the projected Euclidean control range. Taking both endpoints for
every difference and both positive extreme weights encloses each entry.
Include the analysis/source span length ratio. With a wider source this is
conservative; source corners cannot serve as child lower witnesses. With
entrywise absolute enclosure M of E, let e=||D⁻¹ M D||F. For e<1,

    JD = AD (I + D⁻¹ E D),
    κ₂(JD) ≤ ||AD||F ||D⁻¹B||F (1+e)/(1−e).

Rational arithmetic throughout the inequalities, square roots rounded **up**
to multiples of 10⁻⁸. The proof holds simultaneously on all uniform children
of a plan, including their boundaries. Native regularity supplies orientation.
The same contraction bound also precludes two distinct preimages in a single
convex child: integrate the preconditioned Jacobian along their joining line.
No assertion of disjoint images between different parents or CAD fidelity
beyond the original native audit. Nonregular maps are excluded only for this
strict class; their singular quadrature profiles are not being invalidated.

For a lower witness use the product of the norm of column i of J and row k
of J⁻¹, multiplied by n_k/n_i. This cannot exceed κ₂(JD). Maximize over
corners and indices then minimize over plans for a budget obstruction;
i=k removes all scale dependence for an angle obstruction. `split` means
first **proved** plan (product then lexicographic order), not optimality or
proof that the original fails. Failure of an upper proof is inconclusive.

**Checks passed** on both inputs. Independent numerical parent B-splines vs
extracted BPoly on 5³ sites per span: worst normalized derivative discrepancy
3.17e−15 (complete) and 3.57e−15 (earlier); no sampled cap contradiction.
The two evaluations share rational projection code; neither constructs the
exact proof. Exact rectangle adjacency agreed with the independent floating
trace matcher. Six test methods include 50 seeded affine boxes and transformed
copies, skew and budget counterexamples, nonpositive weight, missing boundary,
swap and inconclusive cases. These are engineering checks, not a population
estimate. Neither the sampled singular-map condition nor a local κ bound
is a stiffness condition number or an analysis certificate.
