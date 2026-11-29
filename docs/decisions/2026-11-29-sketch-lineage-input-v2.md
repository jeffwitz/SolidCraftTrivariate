# Decision: explicit sketch lineage input v2

**Date:** 2026-11-29

**Status:** Accepted by the project owner

**Scope:** Polygonal sketch-layer inputs and the SolidCraft adapter

## Decision

Design topology requires persistent source identity. New sketch-layer inputs
that request semantic design topology use a strict versioned contract with an
explicit operation ID and an explicit entity ID for every directed sketch
segment. Production code must never manufacture these IDs from coordinates,
vertex order, block IDs, or geometric matching.

The input shape is:

```json
{
  "family": "sketch_layers_v2",
  "base_operation_id": "feature:extrude:stable-id",
  "outer": {
    "id": "outer-loop",
    "vertices": [[0, 0], [40, 0], [40, 30], [0, 30]],
    "entity_ids": ["edge-a", "edge-b", "edge-c", "edge-d"]
  },
  "operations": [
    {
      "operation_id": "feature:pocket:stable-id",
      "id": "pocket-loop",
      "vertices": [[10, 8], [20, 8], [20, 18], [10, 18]],
      "entity_ids": ["wall-a", "wall-b", "wall-c", "wall-d"],
      "z_interval_mm": [0, 8],
      "operation": "remove"
    }
  ],
  "height_mm": 12
}
```

`base_operation_id` identifies the operation that creates the stock. Each
material operation has its own `operation_id`. For a loop with `n` vertices,
`entity_ids[i]` identifies the directed segment from `vertices[i]` to
`vertices[(i + 1) mod n]`. IDs are nonempty and unique within their operation;
operation IDs are unique within the body. A loop rotation or reversal must
carry each entity ID with its directed segment. Planner winding normalization
preserves this pairing.

Builder roles remain a closed kernel vocabulary (`cap_start`, `cap_end`,
`lateral`, `pocket_floor`, `pocket_wall`, `through_wall`, `bore_wall`,
`treatment`). A face derived from a sketch segment carries the corresponding
segment ID. A cap or floor role may omit an entity ID where the role does not
refer to one source segment.

## Compatibility policy

This is not a promise to migrate historical recipes. Existing v1 inputs may
continue through their current V-rep build path, but no semantic design B-rep,
host selection identity, or face lineage may be inferred for them. New
lineage-capable inputs use v2 and fail explicitly if the required IDs are
missing or duplicated. Do not add automatic ID generation, dual-write logic,
or a migration shim.

This decision changes the kernel/plugin input contract only. SolidCraft itself
does not need modification: when available, the adapter passes its stable
timeline feature IDs and sketch-curve IDs into the v2 input.

## Consequences

- The polygon planner must carry IDs from parsing through arrangement,
  subdivision, layer construction and audited exterior patches.
- Reversing or cyclically rotating a loop must preserve the segment-to-ID
  association exactly.
- Legacy inputs remain geometrically usable only through their existing V-rep
  semantics; design export refuses them with `LineageUnavailable`.
- The SolidCraft adapter can only request design export after it supplies
  stable feature and curve IDs.
- Tests must prove invariance of lineage under translation, axis permutation,
  rigid rotation, scale and loop reindexing with paired IDs.
