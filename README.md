# SolidCraft Trivariate

**Native volumetric CAD, built for isogeometric analysis.**

A Rust research kernel for constructing and editing material directly as persistent rational trivariate NURBS volumes. Rather than starting with a B-Rep and reconstructing its interior for every calculation, the kernel maintains the volumetric model during admitted CAD operations. The STEP boundary is a derived presentation; the native geometry and feature history remain authoritative.

[Scientific manual (Sphinx / RTD)](https://jeffwitz.github.io/SolidCraftTrivariate/manual/) · [Manual source](docs/rtd/index.rst) · [Local HTML manual index](docs/site/manual/index.html) · [Interactive gallery](https://jeffwitz.github.io/SolidCraftTrivariate/) · [Plugin](plugins/solidcraft-trivariate/README.md) · [Technical workflows and historical studies](docs/reference-workflows.md)

![Native feature construction tree: changing the depth of a blind pocket replays its opening fillet](docs/site/illustrations/construction-tree.svg)

*Illustrated S4.4 review witness: the isolated-stock path was demonstrated headlessly on [`78ea9c2`](https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/docs/reviews/2026-12-09-s4-4-pocket-closeout/README.md), not yet integrated into main at the status snapshot below. The section drawings are analytic illustrations of the documented dimensions, not measured kernel renders.*

## Architecture

- **Persistent NURBS parents:** knot insertion, degree elevation and Bézier extraction do not create new logical volumes.
- **Certified construction:** exact interface identities, material coverage and construction-specific validity checks; failures refuse atomically.
- **Native feature history:** the geometric request, selection lineage and replay are independent of a particular display mesh or partition strategy. Immutable sidecar revisions hold checked native state.
- **CAD/IGA separation:** geometric validity, map regularity and analysis admissibility are different. Boundary-parametric singularities may be admitted when certified; elasticity and field spaces are qualified separately.

[Construction philosophy](docs/rtd/reference/kernel-philosophy.rst) · [Persistent parents](docs/rtd/reference/persistent-volumes.rst) · [Native history](docs/rtd/reference/native-feature-history.rst) · [Exact interfaces](docs/rtd/reference/exact-interfaces.rst)

## Current capabilities

Snapshot **9 December 2026**: main [`4b18dac`](https://github.com/jeffwitz/SolidCraftTrivariate/commit/4b18dac7d505254195e0f63120e79c419f67c7e6), S4.4 review candidate [`78ea9c2`](https://github.com/jeffwitz/SolidCraftTrivariate/tree/78ea9c25089febc319b97990389af2b90202ff0d). The candidate is not a main-branch or desktop-GUI release.

<!-- capabilities:start -->
| Capability | Kernel / integration | SolidCraft | Scope |
| --- | --- | --- | --- |
| [Native extrusion](https://github.com/jeffwitz/SolidCraftTrivariate/blob/4b18dac7d505254195e0f63120e79c419f67c7e6/docs/STATUS.md) | Integrated | Qualified native path | Admitted sketch/recipe families; no universal sketch arrangement. |
| [Prepared fillets and chamfers](https://github.com/jeffwitz/SolidCraftTrivariate/blob/4b18dac7d505254195e0f63120e79c419f67c7e6/docs/capabilities/embedded-edge-treatments.md) | Integrated | Qualified, bounded scope | Vertical edges and complete cap contours; not all partial or interacting rims. |
| [Circular through cut / replay](https://github.com/jeffwitz/SolidCraftTrivariate/blob/4b18dac7d505254195e0f63120e79c419f67c7e6/docs/capabilities/through-cut-untreated-parent.md) | Integrated | Qualified D10 headless path | Local replacement or explicitly certified section rebuild. |
| [Native feature history](https://github.com/jeffwitz/SolidCraftTrivariate/blob/4b18dac7d505254195e0f63120e79c419f67c7e6/docs/decisions/2026-12-07-typed-native-operations.md) | Integrated | Qualified, bounded scope | Immutable sidecar, replace/replay, atomic refusal; no universal feature tree. |
| [Exact STEP boundary](https://github.com/jeffwitz/SolidCraftTrivariate/blob/4b18dac7d505254195e0f63120e79c419f67c7e6/docs/reviews/2026-12-08-step-face-orientations/README.md) | Integrated | Qualified on published corpus | Sewing and orientation; S4.4 adds partial-region extraction fix on review branch. |
| [Compact circular blind pocket](https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/docs/capabilities/circular-blind-pocket.md) | S4.4 review | Isolated-stock headless | Five parents first; nine-parent certified fallback; connected kernel qualified separately. |
| [Pocket opening treatment / depth replacement](https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/docs/reviews/2026-12-09-s4-4-pocket-closeout/README.md) | S4.4 review | Isolated-stock headless fillet | Connected-body plugin and desktop GUI remain unqualified. |
| [Compact support of cap edits](https://github.com/jeffwitz/SolidCraftTrivariate/blob/4b18dac7d505254195e0f63120e79c419f67c7e6/docs/plans/2026-12-07-s43-compact-cap-field.md) | Experimental in main | Not qualified | Opt-in field pilot; automatic band selector on separate review branch. |
| [Linear elasticity / higher continuity / THB](https://github.com/jeffwitz/SolidCraftTrivariate/blob/4b18dac7d505254195e0f63120e79c419f67c7e6/docs/results/continuity-followup/README.md) | Integrated, named studies | FieldCraft, named jobs | Separate analysis qualification; no general IGA solver coverage. |
| [IGA on singular compact pocket](https://github.com/jeffwitz/SolidCraftTrivariate/tree/c6ab7759122ac55cd45cb7318f47932ebf02401e) | Separate research branch | Not qualified | One Rust-generated witness; M1/M3 pass; fixed M2 indeterminate, Duffy reference converges. |
<!-- capabilities:end -->

See the [capability reference](docs/rtd/reference/current-capabilities.rst), [development status](docs/STATUS.md) and [S4.4 report](https://github.com/jeffwitz/SolidCraftTrivariate/blob/78ea9c25089febc319b97990389af2b90202ff0d/docs/reviews/2026-12-09-s4-4-pocket-closeout/README.md). The 68 published gallery shapes include historical studies with different construction contracts; they are not a claim of universal feature support.

## Quick start

Requirements: Rust/Cargo, Python 3.10+, Git, Bash and Make. From the repository root:

```sh
cargo build --release --locked --offline
make demo-native
make check-fast
```

A first recipe can be built, audited and exported using the same Rust crate:

```sh
mkdir -p build/demo
cli=target/release/solidcraft-trivariate
"$cli" build tests/references/g2_cross_sketches.recipe.json build/demo/g2-cross.json
"$cli" audit build/demo/g2-cross.json
"$cli" export-step build/demo/g2-cross.json build/demo/g2-cross.step
```

This recipe workflow is a reproducible construction example, not the complete interactive native-history route. See [SolidCraft installation and scope](plugins/solidcraft-trivariate/README.md), [native feature history](docs/rtd/reference/native-feature-history.rst) and [FieldCraft analysis setup](docs/rtd/how-to/solidcraft-fieldcraft.rst).

## Why compact geometry matters

![Comparison of nine and five persistent parents below the floor of a circular blind pocket](docs/site/illustrations/compact-pocket.svg)

S4.4's review candidate selects a single certified Coons disk fill first (five parents total), with a regular nine-parent construction as a certified fallback. Its independent mechanical study is limited to a frozen witness; it does not establish general admissibility of every singular map.

## Validation and research

- [Geometry gallery and reproduction](docs/site/README.md), [native coverage](docs/native-coverage.md), [proof contract](docs/rtd/reference/proof-contract.rst).
- [Continuity and refinement](docs/results/continuity-followup/README.md), [curved pocket fields](docs/results/curved-pocket-fields/README.md), [FieldCraft mechanics](docs/results/fieldcraft-bracket-pa5-mechanics.md).
- [Validation policy](docs/validation.md): targeted T0/T1, integration T2, exhaustive T3 at selected milestones.
- [Contributor instructions](AGENTS.md), [active decisions and status](docs/STATUS.md), [documentation index](docs/README.md).

The kernel is a research implementation with explicit admission limits, not an unrestricted B-Rep replacement or a general multiphysics solver.
