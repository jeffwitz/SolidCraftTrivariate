# Optional G+Smo geometry reader

This directory contains a small, read-only XML audit executable for the S5.1
geometry transfer. It uses G+Smo's compiled `gsFileData` parser to read
`TensorNurbs3` objects and reports each patch's degrees, knot vectors,
parametric domain, control net, weights, and deterministic position and first
derivative evaluations. It does not assemble or solve a mechanical problem.

The upstream revisions used for the current build check are:

| Dependency | Revision |
|---|---|
| G+Smo | `v26.09.0`, `0cf223f37f1ccb367dd7253937cee01c22ef881e` |
| gsElasticity | `48967e96d7c38ec84df62f6cedae275c11a75570` |

The gsElasticity revision is the upstream merge whose message identifies a
G+Smo 26.09 API compatibility fix. Both projects are kept outside this
repository and are not vendored. G+Smo declares MPL-2.0. Its gsElasticity
assembler header carries an MPL-2.0 notice, but the gsElasticity repository
does not publish a root license file or GitHub license classification; verify
the notices for any source file included in a distributed build.

## Reproduce the optional build and reader

From a clean checkout, run:

```sh
tools/gismo/build_pinned.sh /tmp/solidcraft-gismo-s51
```

The script clones the pinned G+Smo release and gsElasticity commit only when
those directories are absent. It refuses to change an existing checkout whose
SHA differs from the pins. It configures G+Smo with the optional
`GISMO_OPTIONAL=gsElasticity` module, builds the `gismo` target without
examples or unit tests, installs to the selected work directory, then builds
the reader against the installed `gismo.pc` file.

To audit an XML emitted by the native exporter:

```sh
tools/gismo/build_pinned.sh /tmp/solidcraft-gismo-s51 /path/to/geometry.xml
```

The reader samples each patch at two fixed fractions of its own non-unit
parametric domain: `(0.271, 0.419, 0.683)` and `(0.637, 0.223, 0.517)`. It
prints physical positions and the 3-by-3 derivative matrix using G+Smo's
documented coordinate-major derivative ordering. These samples are diagnostic;
the asymmetric export fixture and its independent expected values remain the
order/permutation acceptance test.

Set `S51_BUILD_JOBS` to change the number of compilation jobs. The first run
requires network access and a full G+Smo build. No G+Smo dependency is added to
the Rust kernel or the SolidCraft plugin.

## Upstream example for the future solver

`optional/gsElasticity/examples/terrific_linElast_3D.cpp` is the closest
upstream 3D linear-elasticity example. It reads a `gsMultiPatch`, constructs a
`gsMultiBasis`, applies component-wise Dirichlet conditions and vector-valued
Neumann conditions through `gsBoundaryConditions`, constructs
`gsLinearMaterial`, and creates `gsElasticityAssembler<real_t>`. The assembly
and solve calls in that example are deliberately not run by this reader task.
Its XML geometry is not a valid axis-order witness for the SolidCraft export.
