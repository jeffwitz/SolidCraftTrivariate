# G+Smo preflight for swapped and reversed tangents

## Scope

This supplements the identity-oriented partial-interface witness with one
non-identity tangent map. It checks the actual exported XML with the pinned
G+Smo reader, compares rational position/Jacobian samples with an independent
affine oracle, and sends the exported orientation through the explicit
`boundary-map` to the `gsMultiPatch` preflight. It covers this orientation and
named geometry only; it does not enable `conforming-analysis`, qualify an
analysis space, or make a mechanical claim.

The optional binaries were built from G+Smo v26.09.0
(`0cf223f37f1ccb367dd7253937cee01c22ef881e`) and gsElasticity
(`48967e96d7c38ec84df62f6cedae275c11a75570`). The optional reader-support
source, build script, and checks are integrated in this candidate at commit
`1ecad3cd` (original isolated implementation:
`2236de72290004e6a4c9d21f3295f1723749c264`).

## Witness

The first parent maps its local parameters to physical coordinates as
`X=(u, 2v, w)`. Its `u=1` side is connected only over
`v∈[0,1/2], w∈[0,1]`. The second parent has map
`X=(1+u, w, 1-v)`, so its `u=0` side covers that partial face with the tangent
axes exchanged and one direction reversed. Both parent maps have positive
orientation.

The required first-to-second orientation is
`swap=true, flip_first=false, flip_second=true`. The conforming view splits the
large parent at `v=1/2` into two Bezier cells. Its boundary map contains:

- geometry 0, axis 0 upper ↔ geometry 2, axis 0 lower, with the swap and
  reversal above;
- geometry 0, axis 1 upper ↔ geometry 1, axis 1 lower, with identity tangent
  orientation.

The side-map checker verifies full-cell tangent domains and exact coverage of
all temporary sides before passing these relations to the pinned preflight.

## Exact G+Smo reader checks

The pinned reader loaded all three `TensorNurbs3` XML patches. Two samples from
the independent rational references were checked:

1. On the lower large-parent cell, at fraction `(271/1000, 419/1000,
   683/1000)`, the exact parameter is `(271/1000, 419/2000, 683/1000)`, the
   position is `(271/1000, 419/1000, 683/1000)`, and `dX/d(u,v,w)` is
   `diag(1,2,1)`.
2. On the swapped/reversed neighbor at the same local fraction, the exact
   parameter is `(271/1000, 419/1000, 683/1000)`, the position is
   `(1271/1000, 683/1000, 581/1000)`, and
   `dX/d(u,v,w) = [[1,0,0],[0,0,1],[0,-1,0]]`.

Both position and parameter errors were 0; maximum derivative error for each
sample was `1.110e-16` against the `1e-10` diagnostic threshold. This checks
the exported axes and reversal in the actual G+Smo geometry values.

The explicit preflight then loaded the same XML, applied two interfaces from
the boundary-map transport (`topology_source=boundary_map_explicit`) and
reported 54 shared trace pairs, interface trace jump `4.33681e-19`, and
`status=pass`. It does not use `computeTopology`. The driver also runs its
affine patch smoke test, but its solver and residual output are not evidence
in this geometry-transfer check. There was no FieldCraft run or cross-solver
comparison. This does not qualify non-identity orientations beyond the named
map, global DOF equivalence, or any analysis space.

## Reproduction

After the optional pinned reader tools from the companion commit are
available, run from the repository root:

```sh
rtk cargo test --locked --offline --lib gismo_conforming_export::tests
build_log=/tmp/gismo-s51-build.log
tools/gismo/build_pinned.sh /tmp/gismo-s51-pinned | tee "$build_log"
reader_build=$(sed -n 's/^Reader build: //p' "$build_log")
/usr/bin/time -p python3 scripts/gismo/check_conforming_view_witness.py \
  --reader "$reader_build/gismo_xml_audit" \
  --preflight "$reader_build/gismo_elasticity_preflight" \
  --orientation swap-reversed /tmp/sct-conforming-view-swap-reversed-final
```

The integrated Rust tests passed 3/3 (0.05 s test time; 31.90 s total wall
time including compilation). After a fresh pinned reader build, the integrated
end-to-end checker took 3.50 s wall time and emitted:

```text
conforming_view_geometry_oracle patches=3 sample=0 ordinal=0 temporary_block=large-parent::bezier:0:0:0 max_fraction_error=0.000e+00 max_parameter_error=0.000e+00 max_position_error=0.000e+00 max_dX_error=1.110e-16 tolerance=1.0e-10 status=pass
conforming_view_orientation swap=true flip_first=false flip_second=true status=pass
conforming_view_geometry_oracle patches=3 sample=0 ordinal=2 temporary_block=small-parent::bezier:0:0:0 max_fraction_error=0.000e+00 max_parameter_error=0.000e+00 max_position_error=0.000e+00 max_dX_error=1.110e-16 tolerance=1.0e-10 status=pass
gismo_explicit_interface_preflight mode=mapped-export-c0 topology_source=boundary_map_explicit patches=3 interfaces=2 shared_trace_pairs=54 max_interface_trace_jump=4.33681e-19 status=pass
conforming_view_witness artifacts=/tmp/sct-conforming-view-swap-reversed-final
```
