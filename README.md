# SolidCraft Trivariate

## [Open the scientific manual (RTD)](https://jeffwitz.github.io/SolidCraftTrivariate/manual/)

From a file manager, double-click **MANUEL-RTD.html** in the repository root. No build is needed for the published manual.

**Native volumetric CAD, built for isogeometric analysis.**

A Rust research kernel for constructing and editing material directly as persistent rational trivariate NURBS volumes. Rather than starting with a B-Rep and reconstructing its interior for every calculation, the kernel maintains the volumetric model during admitted CAD operations. The STEP boundary is a derived presentation; the native geometry and feature history remain authoritative.

[Interactive gallery](https://jeffwitz.github.io/SolidCraftTrivariate/) · [Plugin](plugins/solidcraft-trivariate/README.md) · [Technical workflows and historical studies](docs/reference-workflows.md)

[Illustrated review: Boolean sketches, offset bands and adaptive THB](docs/offset-thb-review.md) · [PDF for review](docs/offset-thb-review.pdf) — construction, FEM controls, failures and open questions.

![Native feature construction tree: changing the depth of a blind pocket replays its opening fillet](docs/site/illustrations/construction-tree.svg)

*S4.4 is integrated in main. The tree illustrates the validated replay sequence using a deliberately larger, unqualified 0.75 mm fillet to make its geometry visible; the original headless witness uses 0.0625 mm.*

## Which displacement field runs?

Automatic native studies now prefer **certified fitted sweeps** on eligible
untreated extrusions, including a single through or blind cut. The solver
shares displacement traces everywhere and physical derivatives along
compatible axial runs. Other eligible native histories retain immersed
C¹ splines. Explicit THB requests stay immersed.

[Research article (PDF)](article/article.pdf) · [Figures and data](article/README.md) ·
[Why the proofs matter](docs/rtd/reference/certified-sweeps.rst) ·
[Run the default or force immersion](docs/rtd/how-to/prepare-sweep.rst) ·
[Six analytical checks](docs/results/sweep-oracles.md)


[Why the method changed and what the stress maps show](https://jeffwitz.github.io/SolidCraftTrivariate/manual/reference/field-contract.html)
· [Identify a saved solution](docs/rtd/how-to/check-field-contract.rst)

### From a sketch to an approximation space

[Illustrated protocol and comparative results](https://jeffwitz.github.io/SolidCraftTrivariate/manual/reference/atlas-protocol.html)
· [Source](docs/rtd/reference/atlas-protocol.rst) · [Evidence and replay](docs/results/atlas-global-fem.md)

The experimental direct adapter integrates the actual fitted cubic atlas.
Displacements still use a separate **immersed** physical THB grid. On one
rounded two-cut part the constrained fitted alternative passed the jump
checks but missed the dominant notch on section B. Direct immersion found
both dominant ends, with accuracy close to the prior automatic immersed
solve. This is not a new desktop default or a general FEM accuracy guarantee.

## Architecture

- **Persistent NURBS parents:** knot insertion, degree elevation and Bézier extraction do not create new logical volumes.
- **Certified construction:** exact interface identities, material coverage and construction-specific validity checks; failures refuse atomically.
- **Native feature history:** the geometric request, selection lineage and replay are independent of a particular display mesh or partition strategy. Immutable sidecar revisions hold checked native state.
- **CAD/IGA separation:** geometric validity, map regularity and analysis admissibility are different. Boundary-parametric singularities may be admitted when certified; elasticity and field spaces are qualified separately.

[Construction philosophy](docs/rtd/reference/kernel-philosophy.rst) · [Persistent parents](docs/rtd/reference/persistent-volumes.rst) · [Native history](docs/rtd/reference/native-feature-history.rst) · [Exact interfaces](docs/rtd/reference/exact-interfaces.rst)

## Current capabilities

Snapshot **9 December 2026**: main [`b187558`](https://github.com/jeffwitz/SolidCraftTrivariate/commit/b18755876c864c119d548ec51d56e8cc348b0461) integrates the S4.3 compact-band selector as an opt-in library utility and includes S4.4's isolated GUI workflow plus a connected headless witness. See the [current status](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/STATUS.md).

<!-- capabilities:start -->
Implementation snapshot: main `c1d5bea44b0d1c5c0985ad2b058abed7c2e16c78`; S4.4 qualified production tree `c90090f`; status dated 2026-12-12.

| Capability | Status | Library | SolidCraft | Qualification | Scope and limits |
| --- | --- | --- | --- | --- | --- |
| [Native extrusion](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/STATUS.md) | Integrated | Available | Qualified native path | Named sketch and recipe families, signed axial placement and desktop previews | Admitted sketch/recipe families; no universal sketch arrangement. |
| [Prepared fillets and chamfers](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/embedded-edge-treatments.md) | Integrated | Available | Qualified, bounded scope | Generated vertical edges and end rims, plus a nine-sketch SolidCraft CLI sweep | Individual straight or curved sketch edges, tangent chains and whole contours. Unsupported corner transitions and collisions are refused. |
| [Circular through cut / replay](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/through-cut-untreated-parent.md) | Integrated | Available | Qualified D10 headless path | Generated through-cut corpus and D10 witness | Local replacement or explicitly certified section rebuild. |
| [Closed-profile subtractive extrusion](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/transverse-profile-cut.md) | Available in 0.6.4 | Native section and transverse operators | Rectangular stock with supported sketch attachments | Saved desktop lateral cut with four cubic splines; STEP readback | Single certified closed contour. Side cuts admit separable stock and a bounded rectangular crossing of a circular pocket wall and floor. General intersecting spline cuts remain open. |
| [Native feature history](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-12-07-typed-native-operations.md) | Integrated | Available | Qualified, bounded scope | Isolated and named connected witnesses | Immutable sidecar, replace/replay, atomic refusal; no universal feature tree. |
| [Exact STEP boundary](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/2026-12-08-step-face-orientations/README.md) | Integrated | Available | Qualified, bounded scope | OCCT closed-shell and orientation checks | Sewing, orientation and partial-region extraction; native parents unchanged. |
| [Circular blind pocket](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/circular-blind-pocket.md) | Integrated | Available | Isolated GUI; connected headless witness | 50 generated quadrilateral prisms and named connected witness | Five parents first; nine-parent certified fallback; multi-span targets excluded. |
| [Pocket opening treatment / depth replacement](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/2026-12-09-blind-pocket-depth-replacement/README.md) | Integrated | Available | Isolated GUI and headless | Native history replay and isolated host acceptance | Depth increase/decrease and replay; connected GUI remains unqualified. |
| [Compact support of cap edits](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/plans/2026-12-07-s43-compact-cap-field.md) | Integrated, opt-in utility | Available as library API | Not wired to plugin or history default | 50-pose seeded invariance test; first certified band returned | Tries normalized bands 1/16, 1/8, 1/4, 3/8 in order; no monotonicity assumption; refuses if none certify. |
| [G+Smo native parent export](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/gismo-native-parent-export.md) | Integrated | Optional CLI and library | Offline export | Asymmetric rational witness and whole-side interface tests | One XML geometry per persistent parent. Partial interfaces and mechanical analysis qualification are outside the native export contract. |
| [Linear elasticity / higher continuity / THB](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/continuity-followup/README.md) | Integrated, named studies | Available in analysis tools | FieldCraft, named jobs | Named studies only | Separate analysis qualification; no general IGA solver coverage. |
| [Rust mechanics on certified singular maps](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s56-singular-rust/README.md) | Integrated | Rust polynomial Q2, C0 | CLI and Simulation workspace (polynomial Q2) | Native sharp and filleted compact pockets; full stiffness and field comparison with SciPy | Gauss, transverse or pyramid Duffy, and certified mixed sectors. Single collapsed poles require a tied trace. Unsupported zeros refuse analysis. |
| [Uniform h refinement of certified native Q2/C0 fields](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s61-h-refinement/README.md) | Integrated | Rust certified polynomial Q2/C0; exact uniform h levels | CLI, companion and Simulation workspace; Rust only | 50 generated rail cases at h0/h1; native five-parent filleted pocket solved at h0/h1/h2 | Cell budget is plan.max_cells; adaptive, anisotropic and external-engine refinement are not admitted. Display samples currently follow analysis cells; no graphical S6.1 reception yet. |
| [Common C0 mechanical job, Rust and G+Smo](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s52-common-reception/README.md) | Integrated | Optional external G+Smo driver | CLI and Simulation workspace (polynomial Q2) | FieldCraft h0, native through cut, chamfer and regular nine-parent pocket | The regular pocket uses rational Q2 on 34 conforming cells. The chamfer uses polynomial Q2 on the original degree-four geometry. |
| [MFEM serial NURBS elasticity](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/mfem-native-q2/README.md) | Integrated | Optional MFEM 4.9 adapter | CLI and Simulation workspace (polynomial Q2) | 50 affine cases, FieldCraft h0, replayed native through cut and its chamfered successor, and regular nine-parent sharp pocket | Rational Q2 C0 with compatible patch gauges and complete interfaces. The native chamfer uses a polynomial Q2 field on the original NURBS geometry. |
| [Native mechanical Simulation workspace](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s57-simulation/README.md) | Integrated | Revision-bound desktop companion | SolidCraft 0.63, plugin 0.6.18 | Edited five-parent filleted pocket in Rust; drilled part with three engines | Complete semantic face groups, homogeneous isotropic material, constant traction. External engines require supported regular maps. Results opens the current study in FieldCraft 0.10.1. ParaView and the original VTU are available. |
| [Circular pocket floor chamfer](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/circular-pocket-floor-chamfer.md) | Integrated | Native exact conical chamfer | Deep circular rim of compact pockets | Connected native corpus and opening-fillet replay | Positive radial and axial setbacks with clearance. Five persistent parents. A single verified arc selects the circular design edge. |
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

Integrated S4.4 selects a single certified Coons disk fill first (five parents total), with a regular nine-parent construction as a certified fallback. Its independent mechanical study is limited to a frozen witness; it does not establish general admissibility of every singular map.

## Validation and research

- [Geometry gallery and reproduction](docs/site/README.md), [native coverage](docs/native-coverage.md), [proof contract](docs/rtd/reference/proof-contract.rst).
- [Continuity and refinement](docs/results/continuity-followup/README.md), [curved pocket fields](docs/results/curved-pocket-fields/README.md), [FieldCraft mechanics](docs/results/fieldcraft-bracket-pa5-mechanics.md).
- [Validation policy](docs/validation.md): targeted T0/T1, integration T2, exhaustive T3 at selected milestones.
- [Contributor instructions](AGENTS.md), [active decisions and status](docs/STATUS.md), [documentation index](docs/README.md).

The kernel is a research implementation with explicit admission limits, not an unrestricted B-Rep replacement or a general multiphysics solver.

## License

Original project software is available under the [MIT License](LICENSE).
See [third-party notices and scope](THIRD-PARTY-NOTICES.md) before
redistributing software, host integrations, models or documentation.
