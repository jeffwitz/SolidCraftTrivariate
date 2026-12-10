# FieldCraft h0 Rust/G+Smo numerical comparison — r2 protocol

**Kind: Claim. This protocol was frozen before any r2 production mechanics run.**

## Scope and relationship to r1

This is a new, narrow protocol for the single `fieldcraft_x64_y64` h0 geometry.
It compares the already prepared Rust and G+Smo Q2/C0 systems at q16 and q32.
It does not measure solver performance, run warmups or repetitions, compare
other geometry variants, or run refinement levels. The prior r1 protocol and
its stopped record remain unchanged; the r1 selector failure remains a failed
pilot and is not relabeled as an r2 result.

The only preparation change is the audited translation of the historical job
selector `outer/outline` to the current source identity `outer/profile`.
The pinned source model, recipe, mechanical job, analysis manifest, boundary
audit and mapper audit are unchanged. The selector translation is generated
from the pinned audit and manifest, and the r2 runner verifies the resolved
faces before launching either mechanics executable.

## Frozen revisions and inputs

- Rust and G+Smo adapter source commit: `d3bcf91a066a03bdb993e186fb077b50cb135c43`.
- G+Smo source: `0cf223f37f1ccb367dd7253937cee01c22ef881e` (`v26.09.0`).
- gsElasticity source: `48967e96d7c38ec84df62f6cedae275c11a75570`.
- Input-manifest SHA-256: `17c40a6205250a1815aa6323616e99afd60fa4e0a43328d06e4c5611add08bee`.
- Runner SHA-256: `e53417d44ed7537ca79ac6e8b36e9549974506ce71c3015a1323deb0fbcc9b2e`.
- Comparator SHA-256: `3e19321a62366cba3d959b88cc5b712c475ba0bf267fc07ebe6d513468e6c7cc`.
- Preflight plan SHA-256: `7b57e6bd0968d3e04a790b8e07ce6b870ba4cb1d0e2ada95da620dfc51bbc7f7`.
- G+Smo q16 validate-only SHA-256: `79693f130ed5200d378fca4f90072558c5ec2d9435a5493c64c3410955a81a9c`.
- G+Smo q32 validate-only SHA-256: `27dd2f27e19ff51d947a0abf7dc6ed36989a28a9800ea4f0f6888d46d13cad0b`.

The input manifest pins the exact three executables, six source/audit files,
q16/q32 G+Smo bundle payloads and SciPy result files. The SciPy q16 and q32
records from the stopped r1 attempt are reused only because their manifest,
bundle-file and result hashes match these r2 inputs exactly. No SciPy solve is
repeated for r2.

The preflight outputs show 10 patches, 11 interfaces, 38 external sides, 171
scalar Q2/C0 DOFs and 513 vector DOFs. Rust selector resolution and the G+Smo
bundle each identify the same five supported faces and one loaded face. The
loaded area is 320 mm² and the applied resultant is `[2000, 0, 0] N`. Both
G+Smo preflight records declare `mechanics_assembled_or_solved=false` and
`solver_invoked=false`.

## Mechanical problem

- Case: `fieldcraft_x64_y64`, level h0, 10 patches and 11 C0 interfaces.
- Space: rational tensor-product Q2, C0 across analysis cells/interfaces.
- Material: isotropic linear elasticity, `E=210000 MPa`, `nu=0.3`.
- Support: all three displacement components fixed on the five pinned faces.
- Load: uniform `+x` traction of `6.25 MPa` on the one pinned face.
- Expected loaded area and resultant: `320 mm²` and `[2000, 0, 0] N`.
- Quadrature: tensor Gauss-Legendre q16 and q32 per parametric direction for
  both volume and loaded-face integration.
- Solver: native Rust PCG and G+Smo `CGDiagonal`, relative tolerance `1e-10`,
  maximum 20,000 iterations. G+Smo is built without OpenMP; BLAS/OpenMP thread
  variables are set to one for every subprocess.

The bundles, model, job, Q2/C0 maps and physical problem are shared. Rust and
G+Smo assemble and solve independently. The SciPy system is an independent
oracle; no Rust matrix or solution is passed to G+Smo.

## Frozen acceptance gates

These are copied without relaxation from the parent S5.1 comparison protocol.

| Quantity | Gate |
|---|---:|
| q16 and q32 stiffness relative Frobenius defect versus SciPy and between Rust/G+Smo | `<= 2e-8` |
| q16 and q32 force relative 2-norm defect versus SciPy and between Rust/G+Smo | `<= 2e-10` |
| q16 and q32 displacement coefficient error versus SciPy and between Rust/G+Smo | `<= 2e-8` |
| Physical displacement L2 error versus SciPy under independent q32 integration | `<= 2e-8` |
| q16 strain energy versus SciPy and Rust/G+Smo q16 energy difference | `<= 2e-8` |
| Each q16/q32 reported strain energy versus `uᵀKu/2` | `<= 2e-8` |
| Each solver's q16-to-q32 relative strain-energy difference | `<= 5e-8` |
| Independently recomputed reduced residual | `<= 1e-9` |
| Work/energy, force balance and moment balance | `<= 1e-8` |
| Matrix symmetry defect | `<= 1e-12` |
| Loaded area and resultant relative error | `<= 1e-10` |

Each solver must report a successful solve. Missing outputs, failed solver
status, incompatible DOF maps, or a failed gate are recorded as failures. No
threshold, geometry, or input is changed in response to a measured result.

## Commands

The committed plan records the exact executable paths and commands. From the
candidate checkout, the no-solver preflight was run as:

```sh
python3 -B scripts/benchmarking/gismo_fieldcraft/run_h0_r2.py \
  --preflight \
  --input-manifest-sha256 17c40a6205250a1815aa6323616e99afd60fa4e0a43328d06e4c5611add08bee
```

After this protocol and all pinned preflight artifacts are committed and
published, the only admitted production execution is:

```sh
python3 -B scripts/benchmarking/gismo_fieldcraft/run_h0_r2.py \
  --execute \
  --input-manifest-sha256 17c40a6205250a1815aa6323616e99afd60fa4e0a43328d06e4c5611add08bee \
  --sequence-sha256 <SHA-256 of this committed file>
```

The runner recomputes the plan from committed inputs, compares it byte for
byte with the committed preflight plan, verifies both prepared jobs and the
G+Smo validate-only outputs, and executes only the generated q16/q32
Rust-K/F, Rust solve-job and G+Smo commands. Driver-created JSON files are
preserved; stdout and stderr are saved separately. The numerical comparator
then writes a single report with all thresholds and input/output hashes.

## Deferred work

The h1/h2 refinements, additional geometry variants, interface generality,
performance measurements, graphical application integration and C1/G1
continuity are outside r2. They may only start under a separate, explicitly
frozen protocol after the h0 q16/q32 result is reviewed.
