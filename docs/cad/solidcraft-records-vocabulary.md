# SolidCraft direct-record vocabulary probe

Status: labelled host probe, SolidCraft 0.51.2. This document records what the
installed host accepts through `timeline.add` with an inline `ImportRecords`
body. It does not establish a production design-B-rep exporter or a semantic
identity mechanism.

## Reproduce

From the repository root, with `solidcraft-cli` 0.51.2 and `freecadcmd` on
`PATH`:

```sh
sh tests/solidcraft_direct_records/run_probe.sh
sh tests/solidcraft_direct_records/run_shape_probes.sh
```

The scripts create and save disposable documents only under the ignored
`build/solidcraft-direct-records/` directory. The second command builds exact
analytic records, imports them into SolidCraft, selects every face and edge by
the returned index, recomputes, saves and reopens the document, exports each
body to STEP, and reads the STEP files in FreeCAD/OCCT. It writes a reproducible
result matrix to `tests/solidcraft_direct_records/vocabulary.json`.

Host: SolidCraft CLI 0.51.2, upstream revision
`765f26e0d1fc7c66a0d03ea2dae28ee3b65270b8`. The host's `model.faces`,
`model.edges`, `model.body_features`, and `timeline.inspect` schemas were
queried with `solidcraft-cli commands <id> --schemas`.

## R1.1–R1.5 results

| Probe | Host result | Faces / edges / vertices | Volume (mm³) | Area (mm²) | Readback |
|---|---|---:|---:|---:|---|
| R1.1 unit cube | accepted, closed | 6 / 12 / 8 | 1 | 6 | recompute, undo/redo, save/reopen pass |
| R1.2 20×16×12 box with a 6×6 rectangular through-hole | accepted, closed | 10 / 24 / 16 | 3408 | 1720 | STEP valid in FreeCAD/OCCT, one solid |
| R1.3 same box with a 6×6 blind pocket, depth 4 | accepted, closed | 11 / 24 / 16 | 3696 | 1600 | STEP valid in FreeCAD/OCCT, one solid |
| R1.4 full cylinder, radius 5, height 12 | accepted, closed; analytic cylinder and circle edges reported | 3 / 3 / 2 | `300π` | `170π` | STEP valid in FreeCAD/OCCT, one solid |
| R1.5 20×20×12 box with centered radius-5 through-bore | accepted, closed; one cylindrical wall and two planar annular faces | 7 / 15 / 10 | `4800−300π` | `1760+70π` | STEP valid in FreeCAD/OCCT, one solid |

SolidCraft and FreeCAD/OCCT measures match the analytic formulas to floating
roundoff for these exact inputs. The independent formulas are encoded in
`verify_shape_probes.py`; the generated source records, CLI responses, STEP
readback JSON and logs are preserved under `build/solidcraft-direct-records/`
for the local run. The tracked matrix stores the measured values and host
revision.

All 31 face indices and 66 edge indices across R1.2–R1.5 were selectable on the
saved document. `timeline.compute_all` reported zero errors. `file.save_as`
followed by reopening the `.sc` container retained the four bodies, their
topology counts and canonicalized ImportRecords hashes. STEP export from these
direct records produced blank `ADVANCED_FACE` labels (`ADVANCED_FACE('',...)`)
in the inspected files; the direct-record route does not supply semantic STEP
face labels in this probe.

## Identity vocabulary observed

The host-facing model inspection results expose:

- `model.faces`: `index`, `name`, `exact`, `area`, `centroid`,
  `plane_normal`, `point`, and optional cylinder parameters.
- `model.edges`: `index`, `name`, `mid`, `length`, `start`, `end`; selection
  responses can additionally describe a detected line or circle.
- `model.body_features`: body name and timeline feature id/name.
- `timeline.inspect`: the serialized feature definition, including the input
  `records` and the body's `face_origin` array.

The serialized B-rep vocabulary has no per-face or per-edge semantic name or
attribute field. `face_origin` is an array of unsigned 64-bit source-file face
indices, one per B-rep face. Sequential, permuted and sparse values were
accepted and serialized unchanged. These values did not alter the host handles:
faces remained `F<feature-id>:face:<record-index>`, while edge names remained
host-generated face-pair names. `model.faces` and `model.edges` did not expose
`face_origin`. Strings were rejected during feature decoding (`expected u64`).

Consequently `face_origin` is source provenance data, not an available
semantic identity channel. Host handles and record indices are useful for
resolving the result of a probe, but they are not semantic lineage and must not
be used as a stable design identity. The tests do not claim that handles
survive reordering, splitting or edits; those scenarios belong to WP-R2.

## Qualification boundary and preserved failures

The accepted examples qualify the direct-record vocabulary for these five
simple cases only. They do not qualify general spline surfaces, periodic face
identity, persistent identity under topology changes, the design-topology map,
or a production plugin route.

During fixture construction, incomplete periodic records were explicitly
refused with `portable B-rep: a circle or ellipse without its NURBS form` and
`portable B-rep: a cylinder, cone, sphere, ball patch, torus, revolution or
blend without its NURBS form`. Early malformed candidates were also refused
with these diagnostics:

- `edge 0: curve start misses its start vertex by 5 mm`;
- `edge 1: curve end misses its end vertex by 132 mm`;
- `face 0 loop 1 use 0: pcurve start lifts off its edge's curve by 14.142135623730951 mm`;
- `face 0 loop 1 use 0: pcurve start lifts off its edge's curve by 20 mm`;
- `edge's primary use is not its first`;
- SMLib measurement: `an edge tolerance over 1 mm in SMLib`.

These were malformed generator candidates, not accepted host geometry and not
limitations of the qualified final cases. The final generators retain the
analytic NURBS forms, seam p-curves, canonical use order and loop orientation
required by the record contract.

Full cylinder STEP readback confirms that the host retains the analytic
cylinder/circle meaning for this case. The bores use an exact rational
quadratic NURBS circle together with the analytic cylinder definition. This is
not evidence about SolidCraft's retention of arbitrary NURBS carriers.
