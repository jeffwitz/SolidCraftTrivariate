# STEP face-label persistence in SolidCraft

**Status:** STEP label route blocked; direct-record transport passes a synthetic lifecycle probe; kernel lineage integration remains open.

## Observation

The repository exports semantic labels in STEP `ADVANCED_FACE` entities. For
example, `plugins/solidcraft-trivariate/tests/companion/result.step` contains
`outer/stock:cylinder_east:v0` and
`bore/cylinder/wall:cylinder_east:v1`.

I checked the installed SolidCraft host:

```text
solidcraft-cli --version
solidcraft-cli 0.51.2
```

I imported the STEP and queried `model.faces` and `model.edges` in the same
headless run:

```sh
solidcraft-cli run /tmp/edge-id-topology.json \
  --in plugins/solidcraft-trivariate/tests/companion/result.step \
  --results --json-out /tmp/edge-id-topology.out.json
```

`/tmp/edge-id-topology.json` contained read-only `model.faces` and
`model.edges` commands for body `SolidCraft boundary`. `model.faces` returned
names such as `F3:face:0` and `F3:face:1`, not the STEP labels above.
`model.edges` names are generated pairs such as
`F3:face:<n>|F3:face:<m>`. Thus the host exposes names, but this import did not
preserve or expose semantic STEP face labels.

Reproduction artifact identities:

- Source STEP SHA-256: `b7a4556a8b06817357b7f5413de4c17e530f16f69bd4834ccfda4bc158732ac1`.
- Read-only probe script SHA-256: `a382e1562590c5fc1ac9dec5d06c74c28cc9aed4b75c4d0edb9a709e6356417a`.
- Probe output JSON SHA-256: `92d3ccded0692bacfa7ccc33afa2fd87c8eb58b14937087bb2de12b128f758f5`.
- One import/build exposed 16 faces (`F3:face:0` through `F3:face:15`) and
  32 generated edge names.

Existing `plugins/solidcraft-trivariate/tests/fixtures/ribbon-matched-edges.json`
and `tests/live_top_rails/selection-27880.json` also contain generated
`F1:face:<n>` names. They demonstrate that `model.edges` can return adjacent
face names, but neither records a STEP import and neither proves those names
survive recomputation, splitting, edits, or STEP save/reopen.

## Direct internal-record probe

The STEP result does not rule out direct transport. On SolidCraft 0.51.2, a
synthetic cube inserted via `timeline.add` as `type: "import"` with inline
`ImportRecords` and an empty `step` field passed face/edge enumeration,
selection, full recompute, a uniform-scale record edit, undo/redo and
save/reopen. The reproduction and verifier are under
`tests/solidcraft_direct_records/`; the observed result and exact limits are
recorded in `docs/cad/solidcraft-direct-records-probe.md`.

The probe map uses `(host feature ID, canonical records hash, record index)` to
resolve synthetic semantic face/edge IDs. Hashing must use the serialized
records read back from SolidCraft. The generated `F*:face:<n>` strings remain
host selection handles, not semantic identities.

## Remaining blocker

The direct transport is not yet wired to a kernel-produced design B-rep or a
real `DesignTopologyMap`. The probe did not test curved faces, face splitting,
reordering or other topology-changing edits. Before relying on this route for
chamfer/fillet selection, test the actual kernel design records, verify the
sidecar map after recompute and save/reopen, and prove that topology changes
either preserve semantic lineage or return an explicit refusal. Geometry-only
matching must not invent an identity.

The STEP observation remains limited to the imported test body and SolidCraft
0.51.2: this host did not expose the semantic STEP labels in `model.faces` or
`model.edges`. This blocks STEP as the live selection transport only; STEP
remains useful for portable exchange and independent audits.
