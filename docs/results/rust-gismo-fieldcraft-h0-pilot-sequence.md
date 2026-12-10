# Frozen pilot sequence: FieldCraft x64_y64 h0

**Claim type:** quantitative scientific comparison
**Protocol:** supplements, but does not replace or relax, the frozen
[Rust/G+Smo comparison protocol](rust-gismo-fieldcraft-elasticity-protocol.md)
at commit `17cb84e39a15d44f8fa58e248790ad2de18fdeba`.
**State:** sequence frozen before any FieldCraft mechanical assembly or solve.

## Scope

This is a one-case numerical qualification pilot for the `x64_y64` corpus
case at h0. It is not a timing experiment, performance claim, corpus result,
or held-out result. There are no warm-ups, repetitions, order randomization,
or timing summaries. Only this pilot may run until every gate below passes.

The pilot uses the existing 10-patch rational Q2 C0 manifest: 11 explicit
whole-side interfaces, 171 scalar DOFs, 513 interleaved vector DOFs, five
support faces, and one loaded face. Inputs, material, load, solver limits,
quadrature orders, observables, and numerical thresholds are exactly those
of the frozen parent protocol. The only mechanical cases are q16 and the
required h0 q32 quadrature check.

## Frozen input identities

The run must verify, not merely copy, these SHA-256 values:

| Input | SHA-256 |
|---|---|
| Frozen Rust source revision | `8f9639ebc8ab888918dc3722b052476c25911287` |
| Recipe | `5dc34f4b0a41efe68a4bb7886695b7a2c36d7edc41686956591a486412ff6971` |
| Audited model | `82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09` |
| h0 manifest | `44bfb65d8ad672c1184cfa76a89df75db3b1d2d3a990f402aef477664d68be36` |
| Manifest index | `79188b1c7c522b2d8aec5d92399a93868b52087f72db1f866a106421335fcbc7` |
| Rust canonical h0 map | `780c34c6875098c7cb9ed4b42e9e3fd3b2ca07c33500156b176f3780a7d9f2e6` |
| G+Smo expected h0 map | `674c7b0fe118df6ef2dd6a8277af1a74324f6a424d5305865b9a22c050ecde52` |
| G+Smo native mapper audit | `df3476d40cd831c0c5cce032db14d4cfeb20eeb966900e5f3e9b3118d890e59a` |
| Support/load geometry audit | `de2d4f5c66bf734b061230188da6c065c852f7d96de790c6cfb0cecd9a0ff524` |
| Independent geometry oracle | `962cb666866372b42aae7a93df3ad67e66a63c979712e7c6313f48470e18a74f` |
| Mechanical job fixture | `880fc30e248a832fdc7084dbec4353e262e2e4d5e839fc9e5625de37de72b295` |
| Frozen campaign environment snapshot before the new solver binary | `d65aa713e74556258250a5ff954595596433cf1973b10d7bf75d9e06cefb7dcb` |

The bundle converter and all generated bundle files must also be SHA-256
recorded before the first solver invocation. The h0 `geometry.xml`, exact
source manifest, boundary map, analysis map, and export audit are retained for
both quadrature requests. The q16 and q32 bundles must differ only in their
declared quadrature metadata and hashes.

## Preconditions

No SciPy FieldCraft assembly, Rust FieldCraft assembly/solve, or G+Smo
FieldCraft assembly/solve may start before every item below has a committed
or immutable pre-run record:

1. Rebuild the five frozen models from their recipes with the pinned Rust
   source and pass the byte-identical model and topology gate.
2. Verify the frozen manifest index, h0 manifest, exact source-derived
   control net, canonical Rust map, native G+Smo mapper audit, and the
   all-manifest support/load audit.
3. Generate q16 and q32 bundles with the pinned converter. Read both XML
   files with the pinned `gsFileData` parser; check patch order and all
   explicit interfaces and boundary identities against their sidecars.
4. Build the actual FieldCraft mechanics executable from G+Smo
   `0cf223f37f1ccb367dd7253937cee01c22ef881e` and gsElasticity
   `48967e96d7c38ec84df62f6cedae275c11a75570`. Record build options,
   executable SHA-256, linked-library identities, compiler, and source
   checkouts. The executable must report `quA=0`, `quB=16|32`,
   `CGDiagonal`, tolerance `1e-10`, maximum 20,000 iterations, and explicit
   C0 topology. It must not infer interfaces with `computeTopology()`.
5. Build the Rust h0 matrix/load adapter and the frozen Rust CLI from the
   unchanged protocol source. Record both binary hashes and verify the
   neutral map against the Rust h0 Q2 DOF map.
6. Verify the locked SciPy environment and pass the existing affine patch,
   tiny independent C0 multipatch, and frozen structural-manifest tests.
7. Refresh and check `campaign_environment.json` after all executables have
   been built. It must include the final Rust and G+Smo mechanics executable
   hashes, oracle environment, thread settings, CPU selection, host
   `powersave` governor, and the fixed protocol environment. Run every solver
   in a fresh child process through
   `with_campaign_environment.py`; do not change the host governor.
8. Commit a machine-readable pre-run record containing the bundle output
   hashes, Rust and G+Smo executable hashes, oracle environment hash,
   refreshed environment-manifest hash, command lines, and this sequence
   file's SHA-256. The G+Smo pilot option must reject any sequence SHA other
   than the committed file's actual SHA.

If any prerequisite is missing or fails, stop before mechanical assembly.
Do not treat a metadata-only environment probe or synthetic affine solve as
the FieldCraft pilot.

## Ordered pilot procedure

Use the exact q16 and q32 h0 bundle generated above. Retain all standard
output, standard error, JSON outputs, exit codes, and hashes. Never retry
with changed settings or thresholds.

1. **Independent oracle, q16 and q32.** From the frozen manifest, independently
   assemble the full canonical stiffness and traction vectors, impose the
   frozen support values, solve with SciPy sparse direct `spsolve`, and save
   K, F, the displacement vector, free/fixed IDs, reactions, energy, residual,
   area, resultant, and moment. The oracle may use its frozen independent
   NumPy/SciPy implementation; it must not import Rust, G+Smo, or their
   mechanical routines.
2. **Rust, q16 and q32.** Assemble K and F from the exact neutral manifest
   through the Rust Q2 elasticity and surface-load routines. Run the frozen
   `solve-job` implementation on the byte-identical source model with the
   protocol's exact support/load selectors and an empty h0 refinement plan.
   Save the full canonical maps and solver result. The assembly-only driver
   must identify its output as unsolved; it is not itself the Rust solution.
3. **G+Smo/gsElasticity, q16 and q32.** Read the corresponding bundle, install
   all 11 interface pairs explicitly with their swap/flip maps, construct the
   unrefined rational Q2 basis, apply the five Dirichlet faces and one
   traction face, assemble, and solve with `CGDiagonal`. Save K, F, canonical
   coefficient maps, displacement, free/fixed IDs, reactions, energy,
   residual, area, resultant, moment, solver status, iteration count, and
   active option values.
4. **Compare only after all runs finish.** Remap each result to the frozen
   Rust canonical scalar and interleaved vector IDs. First apply the frozen
   protocol's q16 matrix, force, displacement, energy, residual, equilibrium,
   and symmetry gates against the independent oracle and between the two
   engines. Then apply its q16-to-q32 energy adequacy gate separately to the
   SciPy, Rust, and G+Smo results. Do not include any timing statistics.

## Acceptance and stop rule

All thresholds are exactly those in the frozen parent protocol. In
particular, the q16 stiffness defect is at most `2e-8`; force defect at most
`2e-10`; coefficient displacement and strain-energy errors at most `2e-8`;
independent reduced residual at most `1e-9`; work, force and moment balance at
most `1e-8`; matrix symmetry defect at most `1e-12`; and each solver's h0 q16
versus q32 strain-energy difference at most `5e-8`. The existing independent
surface audit's area/resultant/moment tolerance remains `1e-10`; the assembled
force-vector gate is separate.

Any failed, indeterminate, missing, or nonconverged gate stops this pilot.
Preserve the failure, do not tune the protocol or inputs, and do not start the
corpus or held-out runs. No performance comparison is authorized by this
document. A successful pilot clears only the explicitly tested x64_y64 h0
q16/q32 numerical gate; it does not qualify h1/h2, the other cases, the
held-out case, performance, general NURBS transfer, or higher continuity.
