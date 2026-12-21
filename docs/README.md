# Documentation

## [Open the scientific manual (RTD)](https://jeffwitz.github.io/SolidCraftTrivariate/manual/)

Double-click **MANUEL-RTD.html** at the repository root for the published manual.

| Purpose | Location |
|---|---|
| Read offline | Extract the packaged site and open `manual/index.html`. Use the included HTTP launcher for interactive galleries. |
| Edit manual sources | [docs/rtd/index.rst](rtd/index.rst) |
| Preview after `make docs` | `build/manual/index.html` (generated) |
| Edit the project homepage | [docs/site](site/README.md) |
| Check research evidence | [Reviews](reviews/) and [results](results/) |

The source site includes a navigation page under `docs/site/manual/`. Packaging replaces it with the complete Sphinx build.

## Read by purpose

| Need | Entry points |
|---|---|
| Learn | [Three linked exercises](rtd/tutorials/index.rst): plate, radius edit, fitted study. Only the last needs the adapted FieldCraft CLI. |
| Complete a task | [Choose a route](rtd/how-to/choose-route.rst), [prepare a sweep](rtd/how-to/prepare-sweep.rst), [use the desktop](rtd/how-to/solidcraft-fieldcraft.rst), [verify an existing result](rtd/how-to/check-field-contract.rst). |
| Understand | [Crossing construction](rtd/explanation/construction.rst), [closed-span regularity](rtd/explanation/regular-maps.rst), [transport and reuse](rtd/explanation/round-and-reuse.rst), [fitted fields](rtd/explanation/fitted-thb.rst), [immersion and B-reps](rtd/explanation/immersion.rst). |
| Look up a fact | [Shared inputs and receipts](rtd/reference/shared-volume.rst), [public snapshot](rtd/reference/current-capabilities.rst), [geometry and mechanics](rtd/reference/index.rst). |

## For maintainers and agents

Read [STATUS](STATUS.md) first, then [repository rules](../AGENTS.md) and the
active contracts named there. **The manual explains the implementation;
it is not a second decision log.** Use the [source index](rtd/index.rst)
without a Sphinx build. Persistent parents and the oriented span graph are
distinct from field supports, proof subdivisions and display triangles.

| Where to follow a computation | Entry code | Contract |
|---|---|---|
| Sweep from a complete definition | [CLI](../examples/compiled_sweep.rs), [solver selection](../scripts/solve_native.py) | [Shared sweeps](capabilities/canonical-sweeps.md) |
| Crossed sketches, saved parents and protected edit | [Compiler](../scripts/experiments/recipe_hex/cross_native.py), [incidence](../scripts/experiments/recipe_hex/cross_incidence.py) | [Shared crossing](capabilities/canonical-crossing.md), [deformation](capabilities/protected-rim-layout.md) |
| Closed-span regularity | [Straight sweep](../src/exact/sweep.rs), [crossing](../src/exact/box_bounds.py) | [Derivative bounds and their domain](rtd/reference/cad-to-iga.rst#regular-span-certificate) |
| Host exchange and fitted solve | [Companion](../scripts/canonical_crossing.py), [worker](../scripts/experiments/recipe_field/live_thb.py), [assembly](../scripts/experiments/recipe_field/shared_assembly.py) | [Assembly checks](capabilities/shared-thb-assembly.md) |
| Immersed controls | [Physical field](rtd/how-to/refine-physical.rst), [equations](rtd/reference/physical-splines.rst) | [Physical grid](capabilities/physical-grid.md) |

`docs/site/capabilities.json` is the publication registry. After editing it,
run `python3 scripts/sync_public_overview.py --write` then `make check-docs-status`.
Do not edit its three generated tables by hand. For validation and known
limits see the [manual review](reviews/manual-diataxis.md). The [earlier
recipe workflows](reference-workflows.md) and experiments below retain their
original inputs, results and failures; they do not extend today's coverage.

## Understand the kernel first

The illustrated [construction philosophy](rtd/reference/kernel-philosophy.rst)
explains how design features, persistent NURBS volumes and geometric proofs
fit together. Follow it through [parents and spans](rtd/reference/persistent-volumes.rst),
[exact interfaces](rtd/reference/exact-interfaces.rst),
[embedded edges](rtd/reference/embedded-edges.rst),
[pocket terminations](rtd/reference/pocket-terminations.rst),
[exact arithmetic](rtd/reference/exact-arithmetic.rst) and
[the construction and proof contract](rtd/reference/proof-contract.rst).

Each chapter states what changes, what remains invariant, which checks support
acceptance and which configurations are still outside its scope. The
[current status](STATUS.md) and its active capability specifications remain
authoritative for development. Historical experiments below retain their own
representation and analysis contracts.

The [figure workflow](rtd/reference/illustration-workflow.rst) explains the
versioned inputs and the commands `make docs-figures`, `make check-docs-figures`
and `make docs-html`. A prose or diagram edit can be checked without replaying
the geometry qualification corpus.

## Design and implementation

| Question | Where to look |
| --- | --- |
| Where does continuity change the mechanical field? | [Continuity and manufactured elasticity](results/inherited-continuity/README.md), [interface census](results/support-census/README.md), [source support recovery](spline-support-s1.md) |
| Which original chart partitions support edge treatments? | [FieldCraft and S3 fixed-partition rim experiments, qualification and STEP files](results/fixed-rims/README.md) |
| How are crossed-tool Boolean results reproduced? | [Constructor and oracle](crossed-tool-boolean.md), [interface mechanics](results/crossed-interface-iga/README.md) |
| What are the requirements and acceptance criteria? | [Kernel specification](kernel-requirements.md) |
| How does a sketch become a volumetric model? | [Illustrated construction](rtd/explanation/construction.rst), [extraction and field](rtd/reference/cad-to-iga.rst) |
| Which native profiles and imported curves are supported? | [Primitive templates](gabarits-primitives-nurbs.md), [NURBS strip extrusion](nurbs-sketch.md), [crossed NURBS profiles](nurbs-cross.md), [intersecting cylinders](steinmetz.md) |
| How is a partition selected? | [Regular cells first](rtd/explanation/regular-maps.rst), [deform before repartitioning](decisions/2026-12-21-deform-before-repartition.md). Other profiles: [convex-host planner and measured results](convex-host-rings.md), [pocket partition comparison and lower bounds](partition-poche-comparaison.md), [curved sketch corpus](galerie-esquisses-courbes.md), [FieldCraft bracket comparison](results/fieldcraft-compact.md) |
| Which properties have certificates? | [Construction and proof contract](rtd/reference/proof-contract.rst), [planar maps](planar-certificate.md), [annular maps](annular-certificate.md), [early interface contract](L1.md) |
| Which edge treatments preserve the block topology? | [Four-block annulus](annulus-four-block-topology.md), [annulus edge states](annulus-original-edge-states.md), [bracket study](results/bracket-native-feasibility.md), [S3 pocket study](results/s3-native-edge-feasibility.md) |

## Experiments and reproduction

Run `make check-published-geometry` to rebuild the gallery downloads, standalone native outputs, FieldCraft bundle and reference recipes with the current kernel. [Reference recipe inventory](results/reference-recipe-replay.md)

The [planar quality report](results/polygon-extrusion-quality/README.md) separates in-plane distortion, near-flat corners, and extrusion aspect on the 45 published polygon models. The [current polygon study](convex-host-rings.md) covers 45 corpus cases and 12 supplemental sketches. To refresh all 68 models, build the release CLI and run `python3 scripts/gallery_catalog.py`. In a Python environment with the FreeCAD modules available, `python3 scripts/check_gallery_geometry.py --read-step` additionally verifies that every native STEP imports as one valid solid with closed shells. The [gallery regeneration guide](site/README.md) describes the inputs and published files.

- The [FieldCraft replay guide](results/fieldcraft-replay/README.md) links the downloadable bundles. The [STEP comparison](results/fieldcraft-kernel-replay.md) and [PA5 energy-versus-DOF study](results/fieldcraft-bracket-pa5-mechanics.md) document different checks on the bracket.
- The [local fillet cost report](results/local-fillet-cost-20261125.md) records the cost of refinement. The [directional quadrature protocol](lot-m12-oracle.md) and [cylinder qualification protocol](lot-p6b-oracle.md) define independent numerical checks.
- The SolidCraft import protocols cover [polygon extrusions](sc5-protocol.md), [circular bores](lot-sc6.md), [oriented sketch planes](lot-sc7.md), [blind bores](lot-sc8.md) and [counterbores](lot-sc9.md). The corresponding kernel protocols cover [interval bores](lot-g21.md) and [counterbores](lot-g23.md).

## Project history and contributor guidance

The [campaign summary](bilan-campagne-20261125.md) gives the outcomes of the initial ten-hour run. The [chronological log](campagne-20261125.md) explains its intermediate results and failures. The [detailed run ledger](campaign-run-ledger.md) retains the individual protocols, implementation revisions, budgets and outcomes. Later work on sketch loops, crossed extrusions and face pockets is recorded in the [multi-loop campaign](cycle-nurbs-multiboucles.md).

The [research positioning](positionnement-campagne-20261125.md), [development workflow study](archive/development-workflow-study.md) and [FieldCraft and SolidCraft design study](archive/fieldcraft-design-study.md) document the project's starting assumptions. For current development conventions, see [STATUS](STATUS.md), the [repository instructions](../AGENTS.md) and the [validation policy](validation.md). The [Luna guide](LUNA.md) is historical context.

The [blind sketch-planner evaluation protocol](sketch-planner-blind-evaluation.md) includes the paired comparison against revision `e5bd5c6`. The [bracket propagation study](results/propagated-bores.md) records block counts, map quality and independent STEP readback for ten controls.

### Editing equations

Keep TeX in Sphinx math roles and directives. The HTML embeds SVG and
assistive MathML so reading the manual works without scripts. After changing
a formula, install Playwright in the Sphinx environment, then run

```sh
python3 -m pip install playwright
python3 -m playwright install chromium
MATH_BROWSER=chromium make docs-equations
make docs-html
```

With Google Chrome installed, omit the browser installation and the
MATH_BROWSER override. Commit the regenerated docs/rtd/equations.json.gz
alongside the source. Normal builds use this cache and require no browser.
