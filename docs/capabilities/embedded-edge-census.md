# Sharp design-edge cell census

Kind: Capability.
Status: inventory qualified on the corpus below. This inventory does not
construct an embedded edge or qualify an edge treatment.
Baseline: `1139d70`, implementing the owner's 2026-12-01 embedded-edge CdC,
section 5.2 and the inventory part of L3.

## Contract

Input is an audited native whole-face cell complex with complete design-face
lineage and a successful native `classify_model` result. The inventory includes
only sharp joins between distinct design faces. Tangent joins and internal
partition seams do not become design edges.

For every open shell segment of a design chain, count distinct material cells
whose complete tensor edge has the same exact parameterized rational trace,
allowing reversal, degree elevation and a positive polynomial homogeneous
gauge. Count all cell edges, including those absent from the external shell:
using only the two exterior cofaces would miss interior fan cells when q > 2.
Whole-face conformity makes q constant on an open segment; a design chain may
contain several segments with different values. Report both counts separately.

Reuse the native V/C/F/X classifier and operation/role/entity lineage. Its
orthogonal-extrusion detector currently identifies source parameter w, not a
fixed world axis. Physical rotations and scales therefore preserve its result;
arbitrary tensor-axis permutations need separate admission. Exact polynomial
sign bounds classify convex/reentrant turns where proved; otherwise record an
unresolved turn, without dropping the edge or inventing a classification.

Missing lineage, invalid geometry, nonunique semantic chains, unsupported face
degrees, ambiguous cell-edge traces and exhausted exact arithmetic are explicit
refusals. The input is never mutated. The census uses no geometric tolerance
and does not certify edit size, offset feasibility, smooth IGA spaces or global
embedded-template coverage.

The qualification corpus replays the 50 seeded multiblock sources from
`tests/edge_treatment_multiblock.rs`, with their original rotations, translations
and uniform scales, and named prism/hole/pocket/NURBS sources. Tests compare
counts under placements and against independent exact physical midpoint
incidences, without calling the production canonical-curve or incidence code.

## Validation and findings

```sh
cargo test --offline --release --test embedded_edge_census -- --nocapture
EMBEDDED_EDGE_CENSUS_MODELS=build/embedded-edge-census/models \
  cargo run --offline --release --example embedded_edge_census -- \
  corpus docs/cad/embedded-edge-census/census.json
```

The three integration tests pass: 50 original generated sources with their
placed/unplaced comparisons, all 30 named sources with six additional rigid
rotations/scales/translations each, and atomic refusals for missing lineage
and a nonpositive homogeneous weight. The final focused run takes 69 seconds
in this workspace. No full CI run is claimed for this diagnostic addition.

All 80 sources build and classify. On the 50 multiblock sources, the 200
vertical design edges have q counts 12/95/74/18/1 for q=1/2/3/4/5. Thus the
93 higher-valence fans are part of the current preparation scope. The complete
machine-readable census is under `docs/cad/embedded-edge-census/`.

The exact independent T1/T2, flip, local collar and sequential section
assessments are recorded in
`docs/plans/2026-12-01-embedded-edge-templates.md`. They distinguish successful
planar preparation from the outstanding native parent, semantic N2 subface
and metric-edit obligations. The inventory is independent of those candidate
construction strategies.
