# Serial MFEM on the common SolidCraft Q2 space

Kind: Capability. Tested revision `5042db83a74e51843d26e47ff922cb1cd24c8e7a`.
The external MFEM release v4.9 is pinned to
`d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec`. GCC 13.3.0, serial,
CPU only, single-thread solve, Gauss–Seidel preconditioned CG.

| Native geometry | Q | Cells | Scalar / free vector DOFs | MFEM energy (N mm) | Relative coefficient difference to Rust | Relative coefficient difference to G+Smo |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| FieldCraft bracket h0 | 16 | 10 | 171 / 423 | 135.44475139053949 | 2.93e-12 | 1.40e-12 |
| Native extrusion | 8 | 1 | 27 / 54 | 0.04335418852536649 | 1.30e-9 | 1.16e-13 |
| Native extrusion and through cut | 8 | 4 | 72 / 144 | 0.042189686141042626 | 5.41e-10 | 1.84e-13 |

MFEM reads the oriented NURBS mesh and independently assembles stiffness and
tractions. The FieldCraft gauge solution for its ten patches uses relative
scales 1, 2/5 and 4/5. Its eleven interfaces share all nine Q2 coefficients
per side. Against Rust, the FieldCraft energy differs by 2.64e-12 and
the total volume by 1.59e-15 relatively. The volume is 32144.77892539 mm³.
The resultant applied load is 2000 N along x, and the relative force
imbalance is 3.40e-12. Physical maps and Jacobians at thirty deterministic
points agree with the independent rational evaluator within 1.79e-15
relatively. The CAD through-cut witness uses E=74500 MPa, nu=0.27 and
traction (0.35,-0.6,2.4) MPa; the bracket uses 210000 MPa, 0.3 and
(6.25,0,0) MPa.

All 50 independently generated rectangular-prism patch tests passed,
including 25 two-parent cases with both a change of homogeneous gauge and
a signed tangential axis permutation. Maximum relative coefficient error
was 4.15e-13. Seven targeted transfer/refusal tests passed. The unmodified
upstream ex2 on beam-hex-nurbs.mesh ran successfully with 21900 unknowns.

At the first trial FieldCraft stopped inside MFEM sparse Dirichlet elimination.
Default sparse zero removal had dropped one transpose slot when a term
cancelled in one direction. The adapter now keeps the symmetric structural
graph on assembly and finalization. The original failed log remains in the
archive. The full qualification was repeated after the fix.

The [compressed artifacts](mfem-5042db83-results.zip) contain the inputs,
MFEM meshes, resolved parameters, mechanical outputs, executable hashes and
nine VTU fields with common parametric sampling. Open `fields/external.vtu`
under a case for the MFEM solution and `fields/external-minus-rust.vtu`
for its difference. The [numeric summary](summary-5042db83.json) includes
the G+Smo result hashes and all comparison thresholds. Archive SHA-256:
`4904a381f741d06e60e6f0e43a5f14417371433fe185f7c6f9e6b87d6379943c`.

## Reproduction

Build using `tools/mfem/build.sh`, extract the archive to a separate directory
and follow the [runner instructions](../../../tools/mfem/README.md).
Use the selected case's `inputs/` folder for the common bundle. A built
solver can rerun a case directly:

```sh
solver="$HOME/.cache/solidcraft-trivariate/mfem/driver/solve_nurbs"
"$solver" "$case/geometry.mesh" "$case/parameters.txt" "$case/recomputed.json"
python3 tools/mfem/test_export.py
python3 tools/mfem/qualification.py "$solver" "$HOME/solidcraft-artifacts/mfem-affine-repeat"
```

The recent native chamfer produced degree-four cells, outside the common Q2
space. General partial interfaces, singular compact-pocket analysis and the
h3 bracket are outside these results.
