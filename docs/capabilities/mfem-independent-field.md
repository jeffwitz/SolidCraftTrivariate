# MFEM polynomial Q2 displacement on native NURBS geometry

The optional serial MFEM adapter accepts an audited regular native NURBS body with
positive weights, clamped tensor knot vectors and complete, oriented matching
interfaces. Geometry degrees and displacement degrees are independent. Exact
homogeneous traces must coincide up to one consistent scalar gauge per patch.
Native design regions must cover each exterior patch face exactly once. Supports
and uniform vector tractions select complete exterior sides through the existing
semantic job resolver. This initial field mode requires a fully clamped face on
every connected component.

The geometry is transferred at its original degrees and knots. MFEM evaluates a
continuous piecewise polynomial triquadratic displacement in element coordinates
through H1_FECollection on that NURBS mesh. The rational isoparametric Q2 mode
remains available separately. The source must have established geometric validity
and regularity. Sampled positive determinants reported by MFEM are diagnostic.
Singular and partial-interface solids are outside this analysis profile.

## Reception

The native rectangular extrusion, through bore and 0.25 mm chamfer produced four
persistent parents with degrees (4,2,1) and (2,4,1), and eight integration cells.
MFEM v4.9 assembled and solved 120 scalar DOFs, 360 vector DOFs, 288 free DOFs.
For E = 74,500 MPa and Poisson ratio 0.27 the energies at q8, q16 and q24 were
0.0408769669559546, 0.0408769411404016 and 0.0408769411400832 N mm.
The q24 relative algebraic residual was 8.35e-14 or below. Each result includes
all 27 Lagrange displacements per cell, native parent ordinal and parametric
domain, along with directly evaluated displacement, strain and stress samples.
Cell-local parametric nodes use w-fast ordering. Force resultants and reactions
are available. Moments from isoparametric control coefficients have no direct
interpretation for this separate field, so this mode omits them.

Fifty seeded independent affine traction solutions on degree-three and degree-four
multispan maps passed the energy, volume, force and residual limits of 1e-8.
The cases include oriented pairs, translations, axis permutations, scale changes
and unequal homogeneous gauges. The largest relative energy error was 1.34e-13.
The existing 50 rational Q2 regression cases also passed. These tests qualify
the named examples and the generated class. No convergence or performance claim
for arbitrary higher-degree shapes is implied.

## Running

Generate the native body, its geometry and boundary maps with the native kernel,
and resolve the mechanical job with scripts/native_analysis/resolve_job.py.
Pass those actual artifacts to the optional adapter:

```sh
python3 tools/mfem/common_job.py --polynomial-q2-body "$body" \
  --geometry-map "$geometry_map" --job "$job" --resolved-job "$resolved" \
  --solver "$solver" --output-dir "$result"
python3 tools/mfem/qualification_polynomial.py "$solver" "$result/generated"
python3 -m unittest discover -s tools/mfem -p 'test_*.py'
```

The existing tools/mfem/build.sh builds the pinned external library and solver.
The general Rust extracted assembly accepts independent geometry and physical
field samples via extracted_space::assemble_sampled. Its ExtractedElement adapter
currently requires identical tensor extraction dimensions for geometry and field,
and accepts degrees 1 through 3. Raising the degree limit alone cannot represent
27 displacement functions and a different geometry lattice. The MFEM result
above exercises the separate field directly.

The common driver accepts `--engine mfem --field polynomial-q2-c0` with the native feature, v1 mechanical job, regular-parent preparer and optional MFEM executable.
