# SolidCraft Trivariate

## [Open the scientific manual (RTD)](https://jeffwitz.github.io/SolidCraftTrivariate/manual/)

From a file manager, double-click **MANUEL-RTD.html** in the repository root. No build is needed for the published manual.

**From sketches to a solid you can edit, export and solve.** On the shared
paths the ordered operations compile into persistent rational trivariate
NURBS volumes. CAD receives their exposed faces; fitted mechanics integrates
on restrictions of the same volumes. A STEP viewer does not reconstruct the
interior. No immersed grid is needed for either shared example below.

[![The same curved cells seen from the outside and inside the two cuts](docs/rtd/reference/images/c5-native.png)](docs/rtd/explanation/construction.rst)

| Start here | What you will check |
| --- | --- |
| **Learn** · [Load a perforated plate](docs/rtd/tutorials/first-volume.rst) | Run without a desktop. Predict the reaction from the loaded area, not the solver. |
| **Try an edit** · [Reduce an outer radius](docs/rtd/tutorials/crossing.rst) → [solve the shared revision](docs/rtd/tutorials/shared-study.rst) | Reopen the example above, compare oriented neighbours and verify a fitted FieldCraft receipt. |
| **Do a task** · [Choose a route](docs/rtd/how-to/choose-route.rst) · [Connect SolidCraft and FieldCraft](docs/rtd/how-to/solidcraft-fieldcraft.rst) | Match the document, profile, job and actual field. |
| **Understand** · [Sketches, cuts and turns](docs/rtd/explanation/construction.rst) → [cell shape](docs/rtd/explanation/regular-maps.rst) → [deformation and reuse](docs/rtd/explanation/round-and-reuse.rst) → [fitted THB](docs/rtd/explanation/fitted-thb.rst) | Distinguish parents, curved hexahedra, field spans and free components. |
| **Look up** · [Geometry and result keys](docs/rtd/reference/shared-volume.rst) · [Manual source map](docs/README.md) | Check what is authoritative and what a certificate proves. |

**Working on the repository?** Start with [STATUS](docs/STATUS.md) and
[AGENTS](AGENTS.md). Use the active capability contract, not a figure or a
historical benchmark, to determine the admitted inputs and refusals.

## Which displacement field runs?

- **Straight extrusion:** the ordinary automatic Rust study at initial
  resolution first tries a fitted sweep where eligible. A [compiled sweep](docs/rtd/how-to/prepare-sweep.rst)
  stores the geometry itself, not just a transient solver preparation.
- **Crossing with two treated edges:** the [dedicated profile](docs/capabilities/canonical-crossing.md)
  uses a fitted quadratic THB space with C⁰ macro traces. It refuses
  incompatible histories. This is not a switch in the ordinary solver.
- **Immersed controls and other native histories:** physical C¹ splines
  remain available on eligible inputs. Physical THB flags do not request
  the shared crossing. [B-rep integration](docs/rtd/explanation/immersion.rst)
  is a separate research route, not a general STEP-only solver.

[From CAD to IGA](docs/rtd/reference/cad-to-iga.rst) · [Pressure study](docs/rtd/tutorials/shared-study.rst) ·
[Six analytical checks](docs/results/sweep-oracles.md) · [Physical splines](docs/rtd/reference/physical-splines.rst) ·
[Gallery](https://jeffwitz.github.io/SolidCraftTrivariate/) · [Plugin](plugins/solidcraft-trivariate/README.md)

## Architecture

- **Persistent NURBS parents:** knot insertion, degree elevation and Bézier extraction do not create new logical volumes.
- **Certified construction:** exact interface identities, material coverage and construction-specific validity checks; failures refuse atomically.
- **Native feature history:** the geometric request, selection lineage and replay are independent of a particular display mesh or partition strategy. Immutable sidecar revisions hold checked native state.
- **[Deform before repartition](docs/decisions/2026-12-21-deform-before-repartition.md):** preserve oriented connectivity on dimensional edits unless geometric or regularity constraints demonstrably require a change. The shared outer round is the first protected example.
- **[Regular cells](docs/rtd/explanation/regular-maps.rst):** the compiled sweep and shared crossing require positive orientation and κ₂(J) ≤ 50 on every closed unit span. Coverage, map regularity and suitability of the displacement field are separate checks.

[Construction philosophy](docs/rtd/reference/kernel-philosophy.rst) · [Persistent parents](docs/rtd/reference/persistent-volumes.rst) · [Native history](docs/rtd/reference/native-feature-history.rst) · [Exact interfaces](docs/rtd/reference/exact-interfaces.rst)

## Quick start

Requirements: Rust/Cargo, Python 3.11+, Git, Bash and Make. From the repository root:

```sh
cargo fetch --locked
cargo build --release --locked --offline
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

## Current capabilities

Select the row for the actual constructor and profile. Each evidence link
has its own scope; headless acceptance is not a desktop test. The snapshot
records the implementation baseline, not the revision of the prose.

<!-- capabilities:start -->
Implementation snapshot: main `ec3b4f1e3739a780597a1ff1ddadba2b42bc3131`; status dated 2026-12-21.

| Capability | Status | Library | SolidCraft | Qualification | Scope and limits |
| --- | --- | --- | --- | --- | --- |
| [Compiled straight sweep](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/canonical-sweeps.md) | Opt-in storage | Rust compiler and solver | CLI; distinct from automatic preparation | Through plate and blind pocket, STEP and exact span readback | One complete untreated extrusion with at most one top cut. Closed spans: det J > 0, κ₂(J) ≤ 50. Rational section and C¹ on compatible axial runs. |
| [Protected core insertion](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/local-cavity.md) | Opt-in | Local removal from a compiled core | CLI | Generated core and collar checks | Retain the exterior. A non-level floor needs the volumetric field. No arbitrary cut through a multi-parent stock. |
| [Shared crossing: CAD, STEP and fitted THB](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/canonical-crossing.md) | Opt-in | Wide native reader and fitted worker (Python required) | Matched signed profile only | Stored span replay, STEP checks and revision-bound studies | Through and blind cubic cuts with separated turns, upper outer round and equal side bevel. Closed spans: det J > 0, κ₂(J) ≤ 50. C⁰ macro traces, L0–L3. |
| [Oriented edit correspondence](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/crossing-connectivity.md) | Diagnostic | Independent face pairing | Offline comparison | Generated complexes and renumberings | Separate logical contacts from the complete labelled cell complex. Matching counts do not prove correspondence. |
| [Protected outer radius edit](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/protected-rim-layout.md) | Shared profile | Reference layout and diagonal transport | Dedicated SolidCraft and FieldCraft editors | Generated edits and two independent edits of C5 | Re-certify the existing layout or refuse. No guaranteed radius interval or automatic repartition. |
| [Reuse of fitted assembly](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/shared-thb-assembly.md) | Opt-in | Local integrated products and sparse assembly | Dedicated worker, off by default | Cold and cached matrix and load checks | Requires matching dependencies, not only geometry. No numerical factorization or solution reuse. |
| [Physical spline field](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/physical-grid.md) | Separate method | Immersed Q2 on eligible native geometry | Ordinary automatic route after sweep eligibility; explicit physical refinement | Uniform and hierarchical native studies | A background field still requires audited material integration. Not arbitrary STEP import. |
| [B-rep immersion control](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/rtd/explanation/immersion.rst) | Research comparison | Surface-flux moments | No general desktop importer | Reconstructed crossing B-rep from source sketches | Named control on a triangulated boundary. Not an automatic fallback for a refused construction. |
| [Native extrusion](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/STATUS.md) | Integrated | Available | Qualified native path | Named sketch and recipe families, signed axial placement and desktop previews | Admitted sketch/recipe families; no universal sketch arrangement. |
| [Prepared fillets and chamfers](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/embedded-edge-treatments.md) | Integrated | Available | Qualified, bounded scope | Generated vertical edges and end rims, plus a nine-sketch SolidCraft CLI sweep | Individual straight or curved sketch edges, tangent chains and whole contours. Unsupported corner transitions and collisions are refused. |
| [Circular through cut / replay](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/through-cut-untreated-parent.md) | Integrated | Available | Qualified D10 headless path | Generated through-cut corpus and D10 witness | Local replacement or explicitly certified section rebuild. |
| [Closed-profile subtractive extrusion](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/transverse-profile-cut.md) | Integrated, bounded profile | Native section and transverse operators | Rectangular stock with supported sketch attachments | Saved desktop lateral cut with four cubic splines; STEP readback | Single certified closed contour. Side cuts admit separable stock and a bounded rectangular crossing of a circular pocket wall and floor. For a separated pair of cubic projections see the dedicated shared crossing. No general spline Boolean. |
| [Native feature history](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/decisions/2026-12-07-typed-native-operations.md) | Integrated | Available | Qualified, bounded scope | Isolated and named connected witnesses | Immutable sidecar, replace/replay, atomic refusal; no universal feature tree. |
| [Exact STEP boundary](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/2026-12-08-step-face-orientations/README.md) | Integrated | Available | Qualified, bounded scope | OCCT closed-shell and orientation checks | Sewing, orientation and partial-region extraction; native parents unchanged. For compact crossing exchange see the separate bounded reduction. |
| [Circular blind pocket](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/circular-blind-pocket.md) | Integrated | Available | Isolated GUI; connected headless witness | 50 generated quadrilateral prisms and named connected witness (S4.4 production tree c90090f) | Separate compact construction: five parents or a regular nine-parent fill. Single-span targets only. |
| [Pocket opening treatment / depth replacement](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/2026-12-09-blind-pocket-depth-replacement/README.md) | Integrated | Available | Isolated GUI and headless | Native history replay and isolated host acceptance | Depth increase/decrease and replay; connected GUI remains unqualified. |
| [Compact support of cap edits](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/plans/2026-12-07-s43-compact-cap-field.md) | Integrated, opt-in utility | Available as library API | Not wired to plugin or history default | 50-pose seeded invariance test; first certified band returned | Tries normalized bands 1/16, 1/8, 1/4, 3/8 in order; no monotonicity assumption; refuses if none certify. |
| [G+Smo native parent export](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/gismo-native-parent-export.md) | Integrated | Optional CLI and library | Offline export | Asymmetric rational witness and whole-side interface tests | One XML geometry per persistent parent. Partial interfaces and mechanical analysis qualification are outside the native export contract. |
| [Linear elasticity / higher continuity / THB](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/continuity-followup/README.md) | Integrated, named studies | Available in analysis tools | FieldCraft, named jobs | Named studies only | Separate analysis qualification; no general IGA solver coverage. |
| [Rust mechanics on certified singular maps](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s56-singular-rust/README.md) | Integrated | Rust polynomial Q2, C0 | CLI and Simulation workspace (polynomial Q2) | Native sharp and filleted compact pockets; full stiffness and field comparison with SciPy | Gauss, transverse or pyramid Duffy, and certified mixed sectors. Single collapsed poles require a tied trace. Unsupported zeros refuse analysis. |
| [Uniform h refinement of certified native Q2/C0 fields](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s61-h-refinement/README.md) | Integrated | Rust certified polynomial Q2/C0; exact uniform h levels | CLI, companion and Simulation workspace; Rust only | 50 generated rail cases at h0/h1; native five-parent filleted pocket solved at h0/h1/h2 | Uniform h only; plan.max_cells is a budget. Separate contracts for selective continuity, external engines and fitted THB. |
| [Common C0 mechanical job, Rust and G+Smo](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s52-common-reception/README.md) | Integrated | Optional external G+Smo driver | CLI and Simulation workspace (polynomial Q2) | FieldCraft h0, native through cut, chamfer and regular nine-parent pocket | The regular pocket uses rational Q2 on 34 conforming cells. The chamfer uses polynomial Q2 on the original degree-four geometry. |
| [MFEM serial NURBS elasticity](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/mfem-native-q2/README.md) | Integrated | Optional MFEM 4.9 adapter | CLI and Simulation workspace (polynomial Q2) | 50 affine cases, FieldCraft h0, replayed native through cut and its chamfered successor, and regular nine-parent sharp pocket | Rational Q2 C0 with compatible patch gauges and complete interfaces. The native chamfer uses a polynomial Q2 field on the original NURBS geometry. |
| [Native mechanical Simulation workspace](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s57-simulation/README.md) | Integrated | Revision-bound desktop companion | Reviewed on SolidCraft 0.63 with plugin 0.6.18; not the shared profile | Edited five-parent filleted pocket in Rust; drilled part with three engines | Complete semantic face groups, homogeneous isotropic material, constant traction. External engines require supported regular maps. Results opens the current study in FieldCraft 0.10.1. ParaView and the original VTU are available. |
| [Circular pocket floor chamfer](https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/circular-pocket-floor-chamfer.md) | Integrated | Native exact conical chamfer | Deep circular rim of compact pockets | Connected native corpus and opening-fillet replay | Positive radial and axial setbacks with clearance. Five persistent parents. A single verified arc selects the circular design edge. |
<!-- capabilities:end -->

See the [capability reference](docs/rtd/reference/current-capabilities.rst)
and [development status](docs/STATUS.md). The gallery includes studies
with different construction contracts; they are not interchangeable.

## Why a smaller fillet need not cost a new partition

![Diagonal motion and redistribution along the contact](docs/rtd/reference/images/round-transport.png)

Shortening the arc leaves more straight edge to fill. Move the centre and
junction together, then distribute the extra length along the contact.
The [protected edit](docs/rtd/explanation/round-and-reuse.rst) rechecks
the span bounds and the oriented neighbours. The [fitted field](docs/rtd/explanation/fitted-thb.rst)
can refine without changing these maps. Neither a low parent count nor
a visually smooth surface is a certificate.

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
