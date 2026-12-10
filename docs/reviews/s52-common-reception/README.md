# C0-independent mechanical field reception

Kind: Capability acceptance on two witnesses.

The report compares independent displacement solves in small-strain isotropic
elasticity. It runs a NumPy field evaluator against their local coefficients.
It verifies the exported physical controls and normalized rational weights
of every cell against the Rust model, accounting for the tensor order.
The error measures are integrals of the displacement and strain differences
over the material domain. Each denominator is the corresponding Rust norm.
The requested tensor Gauss rule is q16 on the bracket and q8 on the drilled
plate. Boundary stresses are sampled separately on each patch.

| Witness | Patches | Scalar / free vector DOFs | Rust / G+Smo energy (N·mm) | Relative energy norm | Relative displacement L2 |
|---|---:|---:|---:|---:|---:|
| FieldCraft h0 | 10 | 171 / 423 | 135.444751390182 / 135.444751390381 | 5.00e−12 | 1.54e−12 |
| Extruded, drilled plate | 4 | 72 / 144 | 0.042189686141194 / 0.042189686141043 | 1.78e−10 | 7.58e−11 |

These values were verified on integration revision `95fb7107fd877c20c42f3bd70dac6be23c8909cf`.
The drilled plate is
12 × 16 × 5 mm with a Ø4 mm through bore. The inputs distinguish this problem
from FieldCraft: E = 74,500 MPa, ν = 0.27 and traction (0.35, −0.6, 2.4) MPa.
Integration recovers 897.16820919 mm³; the analytic disk subtraction gives
897.16814693 mm³. This is a geometric quadrature diagnostic at q8.
The bracket gives 32,144.77892539 mm³. The three VTU files on each witness
have identical coordinates, parameter samples and connectivity. Their tensor
fields reproduce the recorded von Mises stresses. The difference field
represents the stress tensor difference and its own von Mises norm.

## Reproduce the independent checks

    export OPENBLAS_NUM_THREADS=1
    python3 scripts/native_analysis/check_pair_fields.py RUST_RESULT EXTERNAL_RESULT \
      geometry-map.json geometry.xml FIELDS_DIRECTORY

The evaluator reports norms, energy and compliance comparisons, free DOFs,
force agreement, equilibrium, algebraic residuals and VTU consistency.
It accepts a complete, matching, single-span rational Q2 analysis partition.
The verification concerns two named jobs; the existing h1/h2 evidence remains
in the [archived candidate](https://github.com/jeffwitz/SolidCraftTrivariate/tree/0bb73ff6f77a67f2b8d3e4c2773b42c42cc69544/docs/results).
The archived h3 solve is Rust-only (45,951 scalar DOFs and
151.87884083322245 N·mm). No G+Smo h3 result is available.

The native plate history includes the extrusion and through cut. A subsequent
native chamfer can be constructed; it yields degree-four parents outside the
common rational Q2 contract. Singular contact rails and compact blind-pocket
maps require a separately qualified space and integration rule.

## Geometry identity

The saved plate feature contains the four-parent native body and its digest.
The exact bytes in the original body file have SHA-256
`15797e1d4c7b5d91259b4b2f33c37ddee7ea0014b6891593f5d2f75d93640920`;
the embedded body compares equal as JSON and Rust records the same digest in
the mechanical audit after replay. The full feature file SHA-256 is
`19cb5faee5d289cde224175d2383945f94f7b46ac7600ab3f4bd22333c77d1ba`.
The bracket source model SHA-256 is
`82fb0d3f7a0977a47c705886d13632900dc62429be572231fc4f152a38688e09`.

## MFEM on the same inputs

The serial MFEM solver at `5042db83a74e51843d26e47ff922cb1cd24c8e7a`
was invoked through the common Python driver. The inputs and Rust solutions
are those used above. The initial bracket attempt aborted in
`SparseMatrix::EliminateRowCol #4` during essential-boundary elimination.
Keeping structural zeros through stiffness assembly and finalization
preserved the symmetric sparsity pattern. Both jobs were rerun with the
rebuilt binary (SHA-256 `76d773a0a30e80aee3c8a7e4d48ce4999bc59113ed43ac8489c43b1d0276519a`).

| Witness | MFEM energy (N·mm) | Relative energy norm vs Rust | Relative displacement L2 vs Rust | MFEM residual |
|---|---:|---:|---:|---:|
| FieldCraft h0 | 135.444751390559 | 5.64e−12 | 2.90e−12 | 8.27e−13 |
| Extruded, drilled plate | 0.042189686141043 | 1.78e−10 | 7.58e−11 | 4.11e−14 |

The two MFEM comparisons reproduced the Rust DOF counts. The six VTUs
(Rust, MFEM and their difference for each model) passed the same coordinate,
connectivity, displacement and stress checks. The recorded hashes of the
three input files were unchanged. Full numerical checks accompany this report
in `fieldcraft-h0-mfem.json` and `native-cut-mfem.json`.
