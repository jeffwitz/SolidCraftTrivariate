# Connected blind pocket through the SolidCraft host adapter

Status: headless candidate qualification on test-coverage head
`2f5596973f7d794fb3070bfb563064c343eeb47a`; production code is unchanged
from qualified S4.4 production checkpoint `78ea9c25089febc319b97990389af2b90202ff0d`.
This is one generated-by-planner connected witness, not a general connected
body qualification.

## Reproduction

The script creates a closed L-shaped sketch, extrudes it with the native
`rings` planner, creates an attached circle sketch on a selected cap, and
calls the SolidCraft Trivariate `extrude` plugin in finite cut mode. It uses
the plugin and native kernel; no host Boolean or directly injected sidecar is
used.

```bash
python3 scripts/headless_plugin/connected_l_profile.py \
  /tmp/sct-connected-lprofile-final-run \
  /tmp/sct-close-native-pocket-root/target/integration/release/solidcraft-trivariate
```

`WORKSPACE` must be a staged headless-plugin workspace containing `empty.sc`,
`dist/`, `dry.out.json`, and `stage/solidcraft-trivariate`. The run writes its
documents, immutable companion revisions, STEP, audit JSON and summary JSON
under that workspace. The script source is
[`connected_l_profile.py`](../../../scripts/headless_plugin/connected_l_profile.py).

## Planner stock

The native planner produced one body of 1,250 mm^3 and two persistent
parents. `patch0_layer0` has shape `[3,2,2]` because its lateral face contains
the partial interface break; `patch1_layer0` has shape `[2,2,2]` and is a
single-span side arm. Both span 10 mm in the extrusion direction. The
interface maps half of the core face to the full neighbor face.

A 2 mm pocket request in the multi-span core is refused atomically with
`connected_blind_pocket_target_not_single_span_prism`. The source document
hash is unchanged. This records the current target-class limit.

The same request class on the single-span side arm succeeds through the
plugin and typed native history:

- operation `blind_pocket`, engine `native_topology_edit`;
- `CompactCoons`, six persistent parents (`N + 4`), local replacement;
- body status remains `native`;
- the volume is `1,243.7168146928204 mm^3`, equal to `1,250 - 2π`;
- the untouched core parent remains byte-identical in the saved sidecar: 299
  bytes, SHA-256
  `0ce4cb6dd57070e920c662b61028c0112ae6580325e7243a1fac7959bb9d11fd`;
- native feature audit reproduces the saved body and the split-edge STEP
  audit passes.

The native STEP SHA-256 is
`6c64e8e4f255e5aba5ee4de881a18c154057f5ac40d5af41d6b0985b525cc28d` for
the final recorded run.
FreeCAD/OCCT reads one valid, closed solid with volume
`1,243.7168263084252 mm^3`, relative to the host volume by approximately
`9.34e-9`. The default OCCT `BRepBndLib::Add` and FreeCAD `Shape.BoundBox`
report X maximum `16.0714286 mm`, while `BRepBndLib::AddOptimal` and FreeCAD
`Shape.optimalBoundingBox(False, False)` report `15.0000001 mm`. The only
face with the oversized default bound is a B-spline face whose default X
maximum is `16.0714 mm` and optimal maximum is `13.5000001 mm`; its UV and
support domains are `[0,1] x [0,1]`. Every edge's optimal box also ends at
`15.0000001 mm`. This identifies the discrepancy as a conservative default
surface enclosure, not evidence of a trimmed shape protruding beyond the
stock. The roughly `1e-7 mm` numerical envelope remains; no mathematically
exact bounding-box equality is claimed. Reproduction diagnostics are
`scripts/headless_plugin/step_bbox_diagnostic.cpp` and
`scripts/headless_plugin/step_bbox_freecad.FCMacro`.

The full machine-readable output is
`/tmp/sct-connected-lprofile-final-run3/connected-l-pocket-acceptance.json`;
the saved document and companion revisions are under the same directory.

## Scope and next adapter work

This demonstrates a real planner-built connected stock with a partial lateral
interface and an exact unchanged-neighbor check. It does not qualify every
target in that body: the core is multi-span and is currently refused. It does
not cover connected bodies with different local frames or extrusion extents.
The plugin adapter still uses the overall `SectionHistory` height to
recognize the top/bottom sketch plane. That happens to agree with this
uniform-height L extrusion; a later capability must resolve the selected
design face, target parent, local axis and available depth from the current
native body before admitting nonuniform connected stocks.

No connected-body GUI run, connected opening-rim treatment, or replacement of
the pocket depth was executed here. The isolated rectangular-body GUI
reception is reported separately in the S4.4 closeout.
