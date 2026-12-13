# STEP intake for native reconstruction

**Capability, S7.1.** This optional diagnostic reads an existing .step or
.stp via FreeCAD Part and Open CASCADE. Only inspect trusted files in an
isolated environment. It writes one new diagnostic report without replacing
an existing file. No sidecar, source recipe or original history is used.

Run with a Python interpreter configured for FreeCAD and its Part module.

```sh
python3 tools/step/step_inventory.py docs/site/data/fieldcraft_x64_y64/fieldcraft_x64_y64.step fieldcraft-inventory.json
python3 tools/step/check_step_inventory.py
```

## Boundary of the result

- Require one top-level solid with closed shells, positive finite volume
  and a successful OCCT validity check. Reject compounds, loose faces,
  degenerate edges, ambiguous edge identity and missing opposite uses.
  This initial scope excludes sphere poles.
- Inventory outer and inner shells separately. Edge numbers are one-based
  within each shell. A negative sign denotes reversed use. Both uses of a
  seam can belong to the same face. Use OCCT topological identity to resolve
  hash collisions. Face numbers are zero-based within each shell.
- Compute the genus of each connected orientable closed shell from
  V − E + sum(2 − wire count) = 2 − 2g. An enclosed cavity contributes
  another shell. A through hole can raise the genus of one shell.
- Record source SHA-256, reader versions, surface family, face area in mm²,
  orientation, ordered loops, volume in mm³ and maximum OCCT shape tolerance
  in mm. Planarity is an OCCT candidate at reader tolerance, including for
  B-spline surfaces. It is not a certified geometric approximation.
- Indices describe this import only. They are neither STEP entity labels
  nor persistent selection IDs. Reader healing, units and topology must be
  checked against the source before accepting a reconstructed volume.
  No proof of injectivity, Jacobian regularity or mechanical admission is
  implied. There is no native feature, solver input or new document format.

## Checks and dependencies

The optional check uses seed 0x5E71 and 50 independently dimensioned
translated, axis-permuted and scaled bored boxes. It compares round-trip
volume with the analytical cylinder subtraction at relative tolerance 1e-8
and checks face counts and genus. Five gallery STEP files have explicit
shell expectations and transformed copies. Three near misses cover a face,
a compound and a sphere with a degenerate edge.

Tested with FreeCAD 26.3.0 revision eef6e751dc82d110117ed8b0284c5748200db891
and OCCT 7.8.1. These user-installed components are optional. No external
source or binary is vendored. See the [FreeCAD license](https://github.com/FreeCAD/FreeCAD/blob/main/LICENSE)
and [OCCT terms](https://dev.opencascade.org/resources/licensing).
