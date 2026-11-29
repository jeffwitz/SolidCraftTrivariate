# STEP face-label persistence in SolidCraft

**Status:** blocked pending an explicit identity decision.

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

## Blocker and owner input

No alternative identity scheme is selected here. In particular, geometric
matching alone must not invent a host-to-design identity. The campaign needs
either explicit topological lineage from the SolidCraft importer or an owner
approved, experimentally qualified identity mechanism. Before relying on the
generated `F*:face:<n>` names, qualify their persistence through recomputation,
splitting, supported edits, and STEP save/reopen, then verify resolved
identities within the host-reported tessellation tolerance.

This evidence is limited to one host build and one import/build. No save/reopen,
recomputation, split, or supported edit was tested. The probe does not establish
whether labels are lost by STEP parsing or renamed by the host adapter, and it
does not establish persistence of generated face/edge names.
