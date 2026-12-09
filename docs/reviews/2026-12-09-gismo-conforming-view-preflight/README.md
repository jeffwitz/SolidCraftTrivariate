# G+Smo preflight for the temporary conforming view

## Scope

This check exercises the representation prototype returned by
`gismo_conforming_export::export_conforming_geometry_view`. It uses the
existing two-parent partial-interface witness, the pinned `gsFileData` reader,
and the explicit `gismo_boundary_map_v1` preflight. It is limited to geometry
transfer and the reader's explicit interface path. It does not enable the
`conforming-analysis` CLI mode or qualify an analysis basis.

The optional binaries used here were built from G+Smo
`0cf223f37f1ccb367dd7253937cee01c22ef881e` (v26.09.0) and gsElasticity
`48967e96d7c38ec84df62f6cedae275c11a75570`. The optional reader-support
source, build script, and checks are integrated in this candidate at commit
`1ecad3cd`; the original isolated implementation was commit
`2236de72290004e6a4c9d21f3295f1723749c264`. They add no required C++
dependency to SolidCraft.

The mapped preflight also assembles and solves its small affine patch test
through `gsElasticityAssembler` to exercise the explicit C0 constraint path.
That smoke-test solve is not compared with Rust and none of its mechanical
outputs is used as evidence for the frozen FieldCraft claim. The check does
not enable the public `conforming-analysis` mode or qualify an analysis basis.

## Witness and exact oracle

The input has a `large-parent` linear box, with physical map
`X=(u, 2v, w)`, and a `small-parent` box beside only the lower half of its
`u=1` side. `NurbsBody::conforming_view()` creates three temporary Bezier
cells by splitting the large parent at `v=1/2`. The source body is serialized
for the run and remains unmodified.

The checked sample is on temporary cell `large-parent::bezier:0:0:0`, at
fractions `(271/1000, 419/1000, 683/1000)` of that cell's active domain. Its
independent rational oracle is in
`tests/references/gismo_conforming_view/exact-sample.json`:

- absolute parameter: `(271/1000, 419/2000, 683/1000)`;
- physical position: `(271/1000, 419/1000, 683/1000)`;
- `dX/d(u,v,w) = diag(1, 2, 1)`.

The expected point and derivative are computed directly from the affine source
map; they do not call the serializer or G+Smo.

## Results

The pinned reader loaded all three `TensorNurbs3` XML geometries. Their map
ordinals were: 0 = lower large-parent cell, 1 = upper large-parent cell,
2 = small-parent cell. The checker compared the exact sample above against
G+Smo's reported absolute parameter, position, and first derivative. Maximum
errors were 0 for parameter and position and `1.110e-16` for the derivative,
under the diagnostic tolerance `1e-10`.

The boundary map contained two whole-cell interfaces, both with identity
tangent orientation:

- geometry 0, axis 0 upper ↔ geometry 2, axis 0 lower;
- geometry 0, axis 1 upper ↔ geometry 1, axis 1 lower.

`mapped-export-c0` loaded the same XML, applied these interfaces from the
boundary-map transport, and reported `topology_source=boundary_map_explicit`.
It did not infer topology with `computeTopology`. The preflight output showed
3 patches, 2 interfaces, 54 shared trace pairs, and `status=pass`. This
confirms that the pinned reader and explicit interface path can consume this
temporary geometry view.

The existing preflight driver also assembles and solves an affine patch test
through `gsElasticityAssembler` after creating the multipatch. This exercises
the explicit C0 constraint path. This report uses only its XML/topology and
shared-trace fields; its displacement, gradient, residual, quadrature, and
solve outputs are not used as evidence. No elasticity measurement,
cross-solver comparison, convergence result, or performance result is
claimed. Its internal quadratic basis and global numbering are not compared
with the Rust analysis space. General analysis-space compatibility,
injectivity, material coverage, geometric validity, and analysis admissibility
remain unassessed. The CLI `conforming-analysis` mode remains refused.

A clean-source rerun with the hardened `build_pinned.sh` succeeded on the
exact pins above. G+Smo plus gsElasticity and the two reader executables built
in 590.80 s wall time (`user` 2071.60 s, `sys` 85.53 s); the reader path was
`/tmp/gismo-s51-conforming-clean/reader-builds/gismo-0cf223f37f1ccb367dd7253937cee01c22ef881e-gselasticity-48967e96d7c38ec84df62f6cedae275c11a75570-toolchain-39f42e9da82eb9e9-source-4bea8a9655357656-path-97a261ed7982d5d2`.
The generated build manifest SHA-256 was
`cea6b5b2b270dcf9b270f46450c843f24b27ebd5060419a8cf0a427b71837662`.
Against these freshly built executables, the witness checker passed again in
118.04 s wall time (`user` 177.12 s, `sys` 14.91 s), with the same exact
position/parameter result, `dX` error `1.110e-16`, and zero reported trace
jump. Its artifacts are under `/tmp/sct-conforming-view-witness-clean`.

## Reproduction

After the companion optional reader-support change is available, build its
pinned binaries, then run the harness from this repository root:

```sh
build_log=/tmp/gismo-s51-build.log
tools/gismo/build_pinned.sh /tmp/gismo-s51-pinned | tee "$build_log"
reader_build=$(sed -n 's/^Reader build: //p' "$build_log")
python3 scripts/gismo/check_conforming_view_witness.py \
  --reader "$reader_build/gismo_xml_audit" \
  --preflight "$reader_build/gismo_elasticity_preflight" \
  /tmp/sct-conforming-view-witness
```

The script runs the Rust example to write `native-body.json`, `geometry.xml`,
the three mapping/audit sidecars, and `explicit-topology.tsv`, then checks the
exact sample and explicit-interface preflight. The example can also be run on
its own:

```sh
cargo run --locked --offline --example gismo_conforming_witness -- \
  /tmp/sct-conforming-view-witness
```

Observed checker output:

```text
conforming_view_geometry_oracle patches=3 sample=0 ordinal=0 temporary_block=large-parent::bezier:0:0:0 max_fraction_error=0.000e+00 max_parameter_error=0.000e+00 max_position_error=0.000e+00 max_dX_error=1.110e-16 tolerance=1.0e-10 status=pass
gismo_explicit_interface_preflight mode=mapped-export-c0 topology_source=boundary_map_explicit patches=3 interfaces=2 shared_trace_pairs=54 max_interface_trace_jump=0 status=pass
conforming_view_witness artifacts=/tmp/sct-conforming-view-witness-clean
```
