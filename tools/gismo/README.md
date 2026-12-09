# Optional G+Smo geometry and elasticity preflight

This directory contains an optional G+Smo build recipe, a `gsFileData` reader
for S5.1 geometry-transfer checks, and a small `gsElasticity` preflight driver.
The reader reports `TensorNurbs3` degrees, knot vectors, parameter domains,
control nets, weights, and deterministic position/first-derivative values.
The driver assembles affine patch-test witnesses; it is not the FieldCraft
benchmark and its results are not a cross-solver comparison claim.

The pinned sources used for this preflight are:

| Dependency | Revision |
|---|---|
| G+Smo | `v26.09.0`, `0cf223f37f1ccb367dd7253937cee01c22ef881e` |
| gsElasticity | `48967e96d7c38ec84df62f6cedae275c11a75570` |
| G+Smo in-tree Eigen source tree | `36efb24099a8e7637a3ba4117ae1e178160e830e` |

The gsElasticity revision is the upstream merge whose message identifies a
G+Smo 26.09 API compatibility fix. Both projects are kept outside this
repository and are not vendored. G+Smo declares MPL-2.0. The gsElasticity
repository has no root license file or GitHub license classification in the
inspected checkout; `gsElasticityAssembler.h` carries an MPL-2.0 notice. A
first-40-lines scan of 80 C++ source/header files found MPL notices in 61 and
no notice in 19 explicit-instantiation `.cpp` files. This scan is not a legal
conclusion. Do not redistribute or vendor gsElasticity sources until their
file-level notices and distribution terms have been reviewed.

## Reproduce the optional build

From a clean checkout, run:

```sh
tools/gismo/build_pinned.sh /tmp/solidcraft-gismo-s51 | tee /tmp/s51-build.log
reader_build="$(sed -n 's/^Reader build: //p' /tmp/s51-build.log | tail -n1)"
```

The script fetches G+Smo by the pinned `v26.09.0` tag and gsElasticity by its
full pinned object ID; it verifies both resulting full SHAs and verifies that
the tag resolves to the G+Smo SHA. It refuses tracked, untracked, or ignored
source-tree changes before and after each configure, build, and install phase.
Build/install directories are outside both upstream
checkouts and their keys contain both full upstream SHAs plus toolchain and
configuration fingerprints. The reader cache key also includes both SHAs,
the `tools/gismo` source-content fingerprint, its absolute source path, and
the toolchain fingerprint. The script never cleans or overwrites a dirty
checkout.

Each run writes a JSON environment manifest under the printed
`Environment manifest:` path. It records source SHAs, the Eigen tree SHA,
host/platform, compiler/CMake/Git/pkg-config/make versions, zlib, relevant
build environment variables, flags, and output paths. The pinned upstream
sources and resulting binaries remain outside the SolidCraft checkout; the
script does not package or install the G+Smo reader into the product.

To inspect pins, tree cleanliness, cache paths, and the environment without
configuring or compiling:

```sh
tools/gismo/build_pinned.sh --dry-run /tmp/solidcraft-gismo-s51
```

The dry run still fetches missing pinned source checkouts and writes a
manifest. For the source-tree guard checks (both tracked and untracked changes
in each upstream checkout), run:

```sh
tools/gismo/test_build_pinned.sh
```

This test clones the pinned sources into a temporary directory, verifies the
dry-run manifest, injects tracked, untracked and ignored dirty-tree probes,
checks that each is refused, and deletes only its own temporary directory. It needs network
access on the first run. Set `S51_TEST_KEEP_ROOT=1` to keep that test directory
for inspection.

The first run requires network access and a full G+Smo build. Set
`S51_BUILD_JOBS` to change the number of compilation jobs.

## Geometry reader and asymmetric oracle

The build command prints the worktree-specific executable path. To audit XML
emitted by the native exporter, run that printed executable:

```sh
reader="$reader_build/gismo_xml_audit"
"$reader" /path/to/geometry.xml
```

The reader samples each patch at two fractions of its non-unit parametric
domain: `(0.271, 0.419, 0.683)` and `(0.637, 0.223, 0.517)`. It prints
physical positions and the 3-by-3 derivative matrix using G+Smo's
coordinate-major derivative ordering. Those values become a qualified check
only when compared with an independent oracle. The exporter branch provides
an asymmetric rational fixture and exact `Fraction` oracle. Its checker also
validates the geometry-map ordinals and explicitly refuses partial interfaces
that this adapter cannot represent.

```sh
reader="$reader_build/gismo_xml_audit"
preflight="$reader_build/gismo_elasticity_preflight"
python3 tools/gismo/check_asymmetric_witness.py --reader "$reader" --preflight "$preflight" \
  /path/to/gismo-export/tests/references/gismo/geometry.xml \
  /path/to/gismo-export/tests/references/gismo/geometry-map.json \
  /path/to/gismo-export/tests/references/gismo/boundary-map.json \
  /path/to/gismo-export/tests/references/gismo/asymmetric_exact_values.json
```

The checker compares positions and derivatives at rationally specified points
against the independent oracle, checks ordinal XML IDs and the geometry map,
verifies whole-side boundary-map coverage, then runs the mapped C0 gate using
explicit interface records. The observed run on the pinned build took 45.32 s
and passed with maximum position error `2.842e-14`, derivative error
`7.105e-14`, and mapped-interface trace jump `2.22045e-16`. The exact command,
full output, and limitations are in
`docs/reviews/2026-12-09-gismo-s51-preflight/README.md`.

## Topology provenance and preflight gates

The driver provides three modes:

* `affine-patch` and `c0-two-patch` are synthetic API smoke tests. Their
  interfaces are discovered by G+Smo `computeTopology(1e-12)` and the output
  labels them `topology_source=synthetic_computeTopology_only`.
* `mapped-export-c0` reads the actual exported Geometry XML plus a transport
  file generated from `boundary-map.json`. It installs explicit interfaces
  and exterior sides and labels them `topology_source=boundary_map_explicit`.
  It does not infer exported interfaces by proximity or `computeTopology()`.

All three modes use `gsElasticityAssembler`, `E=210000 MPa`, `nu=0.3`, a
diagonal CG solver and Gauss-Legendre quadrature with `q=16` (`quB=16`; this
assembler does not expose a `quRule` option). They check the analytic affine
displacement/gradient and residual. For interfaces they also check that the
matched trace basis pairs map to identical global scalar DOFs for each of the
three displacement components, and measure trace jump. The synthetic modes
do not validate exporter topology. The mapped mode currently refuses maps
whose interfaces are not exact whole-side interfaces; partial interfaces are
not supported.

The asymmetric witness gate is a geometry-transfer and API preflight only.
The FieldCraft geometry, cross-solver comparison, convergence study, and
performance measurements have not been run. In particular, this does not
establish that Rust and G+Smo analysis spaces or global DOF orderings are
identical.

## Upstream example for the future solver

`optional/gsElasticity/examples/terrific_linElast_3D.cpp` is the closest
upstream 3D linear-elasticity example. It reads a `gsMultiPatch`, constructs a
`gsMultiBasis`, applies component-wise Dirichlet conditions and vector-valued
Neumann conditions through `gsBoundaryConditions`, constructs
`gsLinearMaterial`, and creates `gsElasticityAssembler<real_t>`. This
preflight compiles against the same assembler API, but the upstream example's
geometry is not used as an axis-order witness.
