# Claim protocol: Rust versus G+Smo elasticity on FieldCraft brackets

**Claim type:** quantitative scientific comparison  
**Protocol state:** frozen before benchmark measurements  
**Repository input revision:** `8f9639ebc8ab888918dc3722b052476c25911287`  
**Question:** on identical rational geometry, C0 Q2 displacement spaces, loads and numerical tolerances, how do the Rust and G+Smo/gsElasticity assembly and solve costs compare?

This protocol compares only linear, small-strain, isotropic, three-dimensional displacement elasticity on the compact FieldCraft bracket family. It does not qualify peak stress, nonlinear material behavior, general NURBS geometries, or performance outside the listed family and machine. Do not edit thresholds, inputs, or the held-out assignment after collecting any quantitative result. If a pre-run gate requires a change, publish a superseding protocol before running either solver; retain this frozen version and any failed gate.

## Common geometry and frozen source data

The source of truth is each tracked sketch recipe at the repository input revision. The corresponding tracked model JSON is a deterministic audit/readback input. Rebuild each model from its recipe with the Rust CLI at the frozen revision and require byte-identical output to the listed model hash before constructing either analysis space. Use the same model data in both implementations; do not source the mechanical geometry from STEP.

| Case | Set | Recipe SHA-256 | Model SHA-256 |
|---|---|---|---|
| `x64_y64` | corpus | `5dc34f4b0a41efe68a4bb7886695b7a2c36d7edc41686956591a486412ff6971` | `82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09` |
| `x40_y80` | corpus | `7cd26167c2354110dd867709e80a97bb472a8220d54f8a4a51a2c16ee44be2cb` | `ea1b7b4c23f053824dbaf50624a7d4842f6333181806bba2ca8e99f5383faa08` |
| `x80_y40` | corpus | `56b129e5557f9980045f34b7abf1d7ff84f962f11864e5fe14d4daf75e07f6ea` | `0550567e45d3a33d8a0b1c0d0b80b70706047e78507b590662ef069ad5ea3a9a` |
| `x50_y74` | corpus | `c60db6b353933a7055386cfe7d2ebc153be54d534357e04573a265513187173f` | `c30d5f13dd53b3aa9e239b6ce02989269e50d905962cbfa727ac79e6cc46eb39` |
| `x51_y74` | held out | `b33b5b247294ce177dbcffe5510eba0f35a4314d205e0e1df121653a486fe7a4` | `a8235e58da852af1e949f4a4c73bf0440fa5c219c1880495e9248e43d6f6ac15` |

All five models describe the same 60 × 50 × 40 mm L bracket with an inside R6 fillet and two orthogonal through-bores. Each has 10 whole-face blocks and 11 interfaces. The bore radii vary by case as recorded in `docs/results/fieldcraft-compact.md`. The independent STEP/analytic geometry record is `docs/results/fieldcraft-compact-current-oracle.json` (SHA-256 `962cb666866372b42aae7a93df3ad67e66a63c979712e7c6313f48470e18a74f`); use it only as geometry qualification, not as mechanical benchmark output.

The held-out case `x51_y74` is not used to tune conversion, quadrature, solver options, or thresholds. Report it separately after passing the corpus gates. The claim is limited to this bracket family; one held-out parameter variant does not establish generalization to other geometry classes.

## Field spaces, rational weights, multiplicities, and partition

Use the native Rust `solidcraft_nurbs_h1_space_v1` space: each source block is elevated exactly to tensor degree `(2,2,2)` in homogeneous coordinates. The field is rational and uses the same positive rational weights as that Q2 geometry map. At level `h=0`, each of the 10 source blocks is one tensor-product Bernstein element with three Q2 control indices per direction. Identify the nine scalar face coefficients across each whole-face interface, respecting the stored swap/flip orientation; this is C0 continuity. Do not use the historical 48-block partitions, whose Q2 spaces differ.

For `h=1` and `h=2`, uniformly divide every current cell into two children in each parameter direction per level, using exact homogeneous subdivision. This yields 80 and 640 cells, respectively. The equivalent single-patch B-spline description has degree two and internal knot multiplicity two at every dyadic split (`1/2` for h1; `1/4, 1/2, 3/4` for h2) in each direction. The equivalent multi-patch description uses one clamped degree-two Bernstein patch per cell and C0 gluing at every shared face. All original block interfaces and all new child interfaces use the same C0 rule. No adaptive refinement is admitted.

The expected topology-derived scalar counts are 171, 975 and 6,399 at h0, h1 and h2. The corresponding three-component counts are 513, 2,925 and 19,197. These counts are structural acceptance checks, not measured outcomes. The Rust canonical global scalar ID is derived from the exact interface union; its vector convention is interleaved `(3*scalar_id + component)`, with component order x, y, z. Record an explicit G+Smo-to-canonical permutation and the per-cell local-to-global map. A differing count, unexplained coefficient constraint, or nonidentical face map fails the input gate.

The tracked Rust test `tests/fieldcraft_nurbs_h1.rs` constructs the Q2 C0 package from the raw NURBS source and checks that `mechanical_job::solve_job` on that same source has the identical C0 DOF partition. It also checks the fixed/load job at q16. A separate exact static check at the protocol revision confirms, for all five models, that all 11 elevated Q2 interface traces have projectively equal homogeneous controls and a constant proportional weight field. This establishes that C0 matching is representable despite some interfaces having a non-unit constant weight ratio. G+Smo's released elasticity assembler supports multi-patch interface gluing; the concrete converter, refinement map, and assembled mapping still have to pass the pre-run gates below.

## Material, load, and essential conditions

Use the common job fixture `tests/references/mechanical_jobs/fieldcraft_bracket_hex_pa5.json` (SHA-256 `880fc30e248a832fdc7084dbec4353e262e2e4d5e839fc9e5625de37de72b295`) with the following deterministic edits for the frozen cases:

- Material: isotropic linear Hooke elasticity, Young's modulus `210000 MPa`, Poisson ratio `0.3`; no body force.
- Essential condition: all three displacement components are zero on the complete exterior design face `outer/profile` lying on `y=0`.
- Natural condition: constant traction `[6.25, 0, 0] MPa` on the complete exterior design face `outer/profile` lying on `y=50 mm`.
- The loaded face must integrate to `320 mm^2` and resultant `[2000, 0, 0] N`. Units are N, mm and MPa; strain energy is N·mm.
- Set the material/job quadrature order to 16 for primary runs and 32 for h0 quadrature qualification. Replace the fixture's `outer/outline` feature tag with the exact current source tag `outer/profile`. The refinement plan is empty at h0 and uniformly refines every cell at h1/h2.

Do not silently substitute the older `order: 8` job or change the support/load selector by case. The five current source models all carry `outer/profile` and the same exact support/load planes.

## Quadrature and solver configuration

Use tensor-product Gauss-Legendre quadrature with exactly 16 points per direction on every volume span and 16 points per direction on every loaded boundary span for the main runs. For q32 qualification, use 32 points per direction for both volume and boundary integrals at h0. In G+Smo set the rule explicitly to Gauss-Legendre with 16 (or 32) nodes (`quA=0`, `quB=16` or `32`); record the active option dump. In Rust, pass the corresponding `order` to the frozen mechanical job. The previous q8 job is not acceptable. Do not change quadrature order in response to a measured result.

Both implementations use double precision and diagonally preconditioned conjugate gradients on the reduced free-DOF system. Rust uses the native PCG in the frozen repository revision, with relative tolerance `1e-10` and maximum 20,000 iterations. G+Smo uses `gsSparseSolver<>::CGDiagonal` (Eigen conjugate gradients with diagonal preconditioning), with tolerance `1e-10` and maximum 20,000 iterations. Check the solver status and independently recompute the reduced residual; do not compare a failed or nonconverged run as a performance result. Time the solver setup/preconditioner and iterations together as the solve phase.

Use one CPU thread for the primary comparison. Build G+Smo with `GISMO_WITH_OPENMP=OFF` and `GISMO_WITH_PARDISO=OFF`; set `OMP_NUM_THREADS=1`, `OMP_DYNAMIC=FALSE`, `OPENBLAS_NUM_THREADS=1`, and `MKL_NUM_THREADS=1`. Rust runs single-threaded. Do not use GPU or vendor sparse solvers. This is a serial comparison only; no parallel scaling claim is preregistered.

## Pinned software and run environment

| Component | Frozen pin |
|---|---|
| Rust implementation | Repository source revision `8f9639ebc8ab888918dc3722b052476c25911287`; `Cargo.lock` at that revision; release profile |
| Rust toolchain observed at freeze | `rustc 1.99.1 (58cf8f9c3 2026-10-13)`; `cargo 1.99.1 (5f94df478 2026-08-27)` |
| G+Smo | Release `v26.09.0`, commit `0cf223f37f1ccb367dd7253937cee01c22ef881e` |
| gsElasticity | Release `v26.09.0`, commit `48967e96d7c38ec84df62f6cedae275c11a75570` |
| C++ build tools observed at freeze | GNU g++ `13.3.0`; CMake `3.28.3`; `CMAKE_BUILD_TYPE=Release` |
| G+Smo Eigen implementation | `external/gsEigen` from the exact pinned G+Smo tree; record source tree hash and build configuration |
| Independent oracle | Python `3.12.3`, NumPy `2.4.4`, SciPy `1.17.1`; record the complete locked environment |

Use explicit source checkouts for both G+Smo and gsElasticity and record their full `git rev-parse HEAD` values in every run manifest. Do not allow the G+Smo CMake module fetch to follow a moving default branch. At the pinned G+Smo revision, `gsElasticity_HASH` in `submodules.txt` is commented out; its default optional-module fetch can therefore use the repository's current branch head. The pinned gsElasticity SHA must be checked out explicitly and verified after configuration. The official release pages are [G+Smo v26.09.0](https://github.com/gismo/gismo/releases/tag/v26.09.0) and [gsElasticity v26.09.0](https://github.com/gismo/gsElasticity/tree/v26.09.0).

Before each campaign, record CPU model and stepping, microcode, OS/kernel, compiler flags, CPU affinity, clock governor, memory, process/thread counts, and all executable and input hashes. Pin one physical performance core (or one homogeneous core class) for both binaries. Build each executable before timing; compilation is excluded. No result may combine different machines or compiler/build modes.

## Independent numerical oracle and pass thresholds

Before running either production implementation, freeze a benchmark-only oracle derived from `tests/references/mechanical_job.py` (SHA-256 `efa514c4ad78f751eacbef26c9a6f9b1b6252adc91a266deba0d0c6e46885162`) and `tests/references/affine_mechanical_job.py`. It must read the frozen source model plus a neutral per-cell Q2 manifest, reconstruct the rational basis and C0 ID union independently from the model's interface incidence/orientations, and not import or call Rust, G+Smo, or gsElasticity assembly, face selection, constraint, or solver routines. Assemble stiffness and traction with independent NumPy/SciPy code and solve the reduced system with SciPy sparse direct `spsolve`. It must compare both tool outputs in canonical scalar-ID order. The existing Rust oracle is a sound assembly/solve reference for its serialized effective space, but it does not yet independently consume the G+Smo input manifest, so it is not by itself sufficient for this paired claim.

Every case and level must pass all of these gates before its timings enter the comparison:

| Check | Acceptance threshold |
|---|---:|
| Rebuilt model hash and topology | byte-identical source model; 10 source blocks, 11 interfaces; no geometry or topology mismatch |
| Rational interface traces | exact projective control-point equality and one constant positive weight ratio per face; exact C0 scalar map after orientation |
| C0 space dimensions | exactly 171 / 975 / 6,399 scalar DOFs at h0 / h1 / h2 for both tools; vector count exactly 3× scalar count |
| G+Smo/Rust canonical map | exact equality of cell-to-global scalar IDs and component permutation after the recorded G+Smo permutation |
| Load surface | area relative error ≤ `1e-10`; resultant relative error ≤ `1e-10` against `[2000, 0, 0] N` |
| Quadrature adequacy | q16 versus q32 relative strain-energy difference ≤ `5e-8` for each case at h0 |
| Stiffness assembly | relative Frobenius defect versus independent oracle ≤ `2e-8`; Rust/G+Smo cross-defect ≤ `2e-8` |
| Force assembly | relative 2-norm defect versus independent oracle ≤ `2e-10`; Rust/G+Smo cross-defect ≤ `2e-10` |
| Displacement field | relative coefficient 2-norm error after canonical mapping versus independent oracle ≤ `2e-8`; physical L2 error under independent q32 integration ≤ `2e-8` |
| Strain energy | relative error versus independent oracle ≤ `2e-8`; relative difference between Rust and G+Smo ≤ `2e-8` |
| Solve residual | independently computed reduced residual ratio ≤ `1e-9` for each result |
| Work and equilibrium | relative `|fᵀu - 2U|/(2U)` ≤ `1e-8`; force and moment balance ≤ `1e-8` |
| Matrix structure | symmetry defect `||K-Kᵀ||F / ||K||F ≤ 1e-12`; record nonzeros and factor-free solver iterations |

Any failed gate remains failed. Do not omit a geometry, h level, solver failure, or large timing value. A solver result may enter timing summaries only after its numerical gates pass. If a G+Smo constraint path cannot reproduce the exact C0 map, stop before timing and request a new protocol.

## Timing protocol and primary estimand

Run all three levels for all four corpus cases and the held-out case. For each solver and input, perform five untimed warm-ups, followed by 20 timed paired repetitions in fresh processes. Randomize Rust/G+Smo order within each pair with fixed seed `20261209`; retain every run. Timer intervals exclude process startup, file I/O, model creation, geometry audit, knot insertion/conversion, and output serialization, but include volume stiffness assembly, boundary load assembly, constraint/reduced-system setup, preconditioner setup, and solve. Report those excluded setup durations separately as secondary diagnostics if instrumented consistently.

Record, per run: volume/load assembly seconds, solve seconds, total included seconds, iterations, relative residual, scalar/vector DOFs, cell/span counts, stiffness nonzeros, loaded area, resultant, reactions, moment balance, strain energy, peak resident memory, binary SHA, complete input/source hashes, and the environment manifest. The primary runtime is included assembly plus solve time. The primary speed ratio is the geometric mean of paired median runtimes across the 12 corpus case/level combinations (`G+Smo time / Rust time`; values above 1 favor Rust). Report each case and level separately as well.

Compute a 95% percentile bootstrap interval with 10,000 resamples, resampling the four geometry cases as clusters and retaining all three h levels inside a selected case. Use seed `20261209`. Claim a practically meaningful Rust advantage only if the corpus geometric-mean speed ratio is at least `1.10` and the 95% interval lies wholly above `1.0`; claim a G+Smo advantage only if the reciprocal is at least `1.10` and its interval lies wholly above `1.0`. Otherwise report no resolved 10% advantage. Do not pool the held-out case into the corpus estimate; show its three paired ratios separately as a post-freeze check. No performance threshold is applied to peak memory, which is reported descriptively.

## Existing evidence versus frozen study inputs

The required geometry fixtures already exist at the frozen revision. The five recipes and models are hash-listed above; the independent current geometry oracle covers these five solids. The raw-NURBS Rust path is present: the tracked `fieldcraft_nurbs_h1` test calls the mechanical-job solver on the raw model after checking the generated Q2 C0 package. The benchmark driver `scripts/fieldcraft_bracket_pa5.py` already accepts h0/h1/h2 and q16/q32 for the compact 10-block geometry, but only runs the original x64-y64 case.

The old `docs/results/fieldcraft-bracket-pa5-mechanics.md` table is not a frozen input corpus for this comparison. It contains one-run Rust measurements, and the two 48-block partitions are distinct spaces. Its 10-block q16 results may be used for historical context only; none of its timing, energy, or output rows counts as an observation in this claim. The fixture's original job order is q8; the frozen run specification above requires q16 and q32. The source and test files alone do not provide a G+Smo-ready neutral C0 bundle or a G+Smo/canonical-DOF permutation.

## Pre-run gates still to prove

1. Rebuild all five tracked models from their recipes at the frozen Rust revision and confirm their listed hashes. Confirm the geometry oracle hashes and analytic geometry checks before mechanical runs.
2. Freeze and hash a benchmark-only neutral manifest/converter. Demonstrate that it preserves homogeneous geometry controls, rational weights, orientation, each dyadic child partition, C0 multiplicity, and the canonical scalar/vector mapping for every case and level.
3. Configure G+Smo from the exact full SHA above with the exact gsElasticity SHA above. Verify the configured source tree did not fetch or update a moving `master`/`stable` head. Build the actual linear elasticity assembler and confirm its Gauss-Legendre 16/32-node options, `CGDiagonal` convergence settings, and single-thread configuration.
4. Freeze/hash the independent neutral-manifest SciPy oracle and its complete Python environment. Pass the analytic affine patch check, an independent tiny C0 multipatch assembly, and the x64-y64 h0 q16 reference agreement before launching any corpus benchmark.
5. Verify the fixed/load face sets are identical in the Rust and G+Smo adapters for all five inputs; enforce the count, area, force, matrix, load, solution, energy, and residual gates above.

No quantitative Rust-vs-G+Smo benchmark has been run under this protocol. The prior Rust-only values and the pinned dependency source inspection are not measurements for the comparative claim.
