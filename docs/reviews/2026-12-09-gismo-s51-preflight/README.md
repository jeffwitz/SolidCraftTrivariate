# S5.1 G+Smo build and geometry preflight

## Scope and status

This checkpoint builds an optional, pinned G+Smo/gsElasticity toolchain, reads
the SolidCraft Geometry XML through the compiled G+Smo `gsFileData` parser,
compares an asymmetric rational witness with an independent exact oracle, and
runs affine elasticity preflight gates. It does not qualify a Rust/G+Smo
cross-solver comparison and does not run FieldCraft.

The mapped preflight uses one exported two-patch rational witness, complete
patch-side interfaces only, and a q16 affine displacement test. General
partial interfaces, identical Rust/G+Smo analysis spaces and DDL maps, and a
generated 50-case corpus remain unqualified. See
[`gismo-geometry-preflight`](../../capabilities/gismo-geometry-preflight.md).

## Sources and build

Exact source revisions verified after configure, build and install:

| Source | Revision |
|---|---|
| G+Smo | `0cf223f37f1ccb367dd7253937cee01c22ef881e` (`v26.09.0`) |
| gsElasticity | `48967e96d7c38ec84df62f6cedae275c11a75570` (`v26.09.0`) |
| G+Smo in-tree `external/gsEigen` tree | `36efb24099a8e7637a3ba4117ae1e178160e830e` |

Environment observed: CMake 3.28.3, GCC/G++ 13.3, Eigen 3.4, Release, four
build jobs. G+Smo's optional `gsElasticity` module was enabled; PARDISO,
OpenMP, examples and unit tests were explicitly disabled. No upstream source
is vendored or copied into this repository.

Reproduction command:

```sh
/usr/bin/time -p tools/gismo/build_pinned.sh /tmp/gismo-s51-pinned
```

The first clean build of target `gismo` took 526.34 s. The later pinned
configure/build/install and tool rebuild, after making PARDISO explicitly
OFF, took 1.64 s incrementally. The script rechecks both full git SHAs after
G+Smo configure, build, install, and the reader/driver configure and build.
The final external checkout SHAs were:

```text
0cf223f37f1ccb367dd7253937cee01c22ef881e
48967e96d7c38ec84df62f6cedae275c11a75570
36efb24099a8e7637a3ba4117ae1e178160e830e  # external/gsEigen tree
```

License inspection at these pins: G+Smo declares MPL-2.0. The gsElasticity
repository has no root `LICENSE`, `COPYING`, `NOTICE`, or GitHub license
classification in the inspected checkout. Its assembler header contains an
MPL-2.0 notice. A first-40-lines scan found MPL notices in 61 of 80 C++ source
and header files, with no notice in 19 explicit-instantiation `.cpp` files.
This is not a legal conclusion; do not redistribute or vendor gsElasticity
until the file-level terms are reviewed.

## Commands and results

The smoke tests deliberately use synthetic geometries and G+Smo's
`computeTopology()`; they are API checks only.

```sh
/tmp/gismo-s51-pinned/reader-build/gismo_elasticity_preflight affine-patch
```

```text
gismo_elasticity_preflight mode=affine-patch topology_source=synthetic_computeTopology_only patches=1 interfaces=0 local_scalar_dofs=64 free_vector_dofs=24 disconnected_free_vector_dofs=24 shared_trace_pairs=0 max_displacement_error=9.54098e-18 max_gradient_error=2.34188e-17 relative_residual=1.48057e-15 max_interface_trace_jump=0 quadrature=GaussLegendre q=16 solver=CGDiagonal status=pass
real 3.26
```

```sh
/tmp/gismo-s51-pinned/reader-build/gismo_elasticity_preflight c0-two-patch
```

```text
gismo_elasticity_preflight mode=c0-two-patch topology_source=synthetic_computeTopology_only patches=2 interfaces=1 local_scalar_dofs=128 free_vector_dofs=60 disconnected_free_vector_dofs=72 shared_trace_pairs=48 max_displacement_error=3.14804e-13 max_gradient_error=1.89847e-12 relative_residual=4.3613e-11 max_interface_trace_jump=0 quadrature=GaussLegendre q=16 solver=CGDiagonal status=pass
real 6.59
```

The exporter-generated witness path separately loads real Geometry XML and
the explicit boundary map; it does not infer that interface by proximity or
`computeTopology()`:

```sh
/usr/bin/time -p python3 tools/gismo/check_asymmetric_witness.py \
  --reader /tmp/gismo-s51-pinned/reader-build/gismo_xml_audit \
  --preflight /tmp/gismo-s51-pinned/reader-build/gismo_elasticity_preflight \
  /tmp/sct-s51-gismo-export/tests/references/gismo/geometry.xml \
  /tmp/sct-s51-gismo-export/tests/references/gismo/geometry-map.json \
  /tmp/sct-s51-gismo-export/tests/references/gismo/boundary-map.json \
  /tmp/sct-s51-gismo-export/tests/references/gismo/asymmetric_exact_values.json
```

The final run took 46.49 s (`user 45.84`, `sys 0.54`); a prior run of the
same gate took 45.32 s. Both passed. Final output:

```text
asymmetric_xml_oracle patches=2 samples=4 max_parameter_error=1.388e-17 max_position_error=2.842e-14 max_derivative_error=7.105e-14 tolerance=1.0e-10 status=pass
gismo_elasticity_preflight mode=mapped-export-c0 topology_source=boundary_map_explicit patches=2 interfaces=1 local_scalar_dofs=420 free_vector_dofs=396 disconnected_free_vector_dofs=432 shared_trace_pairs=90 max_displacement_error=0 max_gradient_error=0 relative_residual=7.73962e-11 max_interface_trace_jump=2.22045e-16 quadrature=GaussLegendre q=16 solver=CGDiagonal status=pass
real 46.49
user 45.84
sys 0.54
```

The `shared_trace_pairs=90` check verifies that the two traces map to the same
global scalar unknown indices for each of the three displacement components;
the reported `free_vector_dofs` also decreases from the disconnected count
432 to 396. The boundary map currently restricts this check to complete patch
sides.

## Numerical details

The preflight uses `gsElasticityAssembler`, `E=210000 MPa`, `nu=0.3`, a
diagonal CG solver and Gauss-Legendre quadrature. The assembler accepts `quB`
but no `quRule`; q16 is explicitly set with `quB=16` and is printed in the
runtime output. The code applies the affine displacement as three scalar
unknowns, matching gsElasticity's component-wise boundary-condition API.

These are solver/API and one-witness geometry transfer gates, not a
quantitative mechanics claim. No FieldCraft model, Rust/G+Smo energy or
compliance comparison, convergence result, or performance benchmark was run.
The affine smoke gates do not establish equality of the two engines'
analysis spaces or global DOF orderings.

## Follow-up: worktree-specific CMake cache

The first integration rerun exposed a reproducibility issue: the shared
`/tmp/gismo-s51-pinned/reader-build/CMakeCache.txt` recorded the reader source
directory from a different worktree. The build script now derives a 16-hex
cache key from the absolute `tools/gismo` source path and uses
`reader-builds/<key>`. It does not delete or reconfigure the old unkeyed cache.

On this worktree the exact command and path were:

```sh
/usr/bin/time -p tools/gismo/build_pinned.sh /tmp/gismo-s51-pinned
```

```text
-- Build files have been written to: /tmp/gismo-s51-pinned/reader-builds/820a0cf0649276ec
Built /tmp/gismo-s51-pinned/reader-builds/820a0cf0649276ec/gismo_xml_audit
Run it with: /tmp/gismo-s51-pinned/reader-builds/820a0cf0649276ec/gismo_xml_audit /path/to/geometry.xml
real 1.61
```

The XML/oracle and explicit-boundary-map checker was rerun using the new
worktree-specific binaries:

```sh
/usr/bin/time -p python3 tools/gismo/check_asymmetric_witness.py \
  --reader /tmp/gismo-s51-pinned/reader-builds/820a0cf0649276ec/gismo_xml_audit \
  --preflight /tmp/gismo-s51-pinned/reader-builds/820a0cf0649276ec/gismo_elasticity_preflight \
  /tmp/sct-s51-gismo-export/tests/references/gismo/geometry.xml \
  /tmp/sct-s51-gismo-export/tests/references/gismo/geometry-map.json \
  /tmp/sct-s51-gismo-export/tests/references/gismo/boundary-map.json \
  /tmp/sct-s51-gismo-export/tests/references/gismo/asymmetric_exact_values.json
```

It passed again with the same geometry/oracle and C0 gate values; elapsed
`50.74 s` (`user 49.89`, `sys 0.62`).

## Coordinator rerun on the integrated candidate

The coordinator rebuilt the pinned toolchain from the integration worktree at
candidate source revision `694e6638a4892d7459738675e6d500a53aca676c`. The
worktree-specific reader build directory was
`/tmp/gismo-s51-pinned/reader-builds/97a261ed7982d5d2`.

```sh
/usr/bin/time -p tools/gismo/build_pinned.sh /tmp/gismo-s51-pinned
```

The pinned build and tool compilation passed in `27.25 s`. The integrated
export witness was then checked with the binaries built from this worktree:

```sh
/usr/bin/time -p python3 tools/gismo/check_asymmetric_witness.py \
  --reader /tmp/gismo-s51-pinned/reader-builds/97a261ed7982d5d2/gismo_xml_audit \
  --preflight /tmp/gismo-s51-pinned/reader-builds/97a261ed7982d5d2/gismo_elasticity_preflight \
  tests/references/gismo/geometry.xml \
  tests/references/gismo/geometry-map.json \
  tests/references/gismo/boundary-map.json \
  tests/references/gismo/asymmetric_exact_values.json
```

It passed on the integrated tree in `52.36 s` (`user 51.64`, `sys 0.59`):

```text
asymmetric_xml_oracle patches=2 samples=4 max_parameter_error=1.388e-17 max_position_error=2.842e-14 max_derivative_error=7.105e-14 tolerance=1.0e-10 status=pass
gismo_elasticity_preflight mode=mapped-export-c0 topology_source=boundary_map_explicit patches=2 interfaces=1 local_scalar_dofs=420 free_vector_dofs=396 disconnected_free_vector_dofs=432 shared_trace_pairs=90 max_displacement_error=0 max_gradient_error=0 relative_residual=7.73962e-11 max_interface_trace_jump=2.22045e-16 quadrature=GaussLegendre q=16 solver=CGDiagonal status=pass
```

The combined candidate also passed
`cargo test --target-dir /tmp/sct-s51-rust-target --profile iter --locked --offline --test gismo_export`
(5/5, 0.06 s) and
`PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover -s tests/references/gismo_elasticity -p 'test_*.py' -v`
(10/10, 18.975 s). These reruns do not close the FieldCraft pre-run gates
and do not constitute a Rust/G+Smo mechanics comparison.
