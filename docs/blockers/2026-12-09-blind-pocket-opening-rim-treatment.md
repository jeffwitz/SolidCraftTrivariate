# Blind Pocket Opening Rim Treatment Blocker

## Scope

This investigation covers only a fillet or chamfer on the circular opening rim of a blind pocket built by the existing nine-parent constructor. It does not cover the pocket-floor junction or vertex junctions.

## Reproducible witness

`tests/pocket_rim_treatment.rs::blind_pocket_opening_rim_has_no_current_public_treatment_operand_adapter` constructs a 6 × 8 × 5 rectangular prism, then creates an upper circular blind pocket centered at (3, 4), with radius 2 and depth 2. The existing constructor succeeds and produces nine persistent parents. The test serializes that result with `NurbsBody::to_json()` and passes it to the public edge-treatment inventory function, `edge_ops::request::classify_model`.

The exact result is:

```text
Err(RequestFailure {
  code: OperandNotNative,
  details: RefusalDetails {
    explanation: "missing object field",
    ...
  }
})
```

The input remains unchanged. This failure occurs before an opening rim can be resolved or any treatment geometry can be constructed.

## Finding

The blind-pocket constructor returns a `NurbsBody` serialized as `native_nurbs_body_v1` (`parents`, `interfaces`, `boundary_regions`, and `embedded_edges`). The current public edge-treatment classifier first audits the legacy native-model operand (`blocks` and `design_faces`), so it rejects this body representation with `OperandNotNative`.

There is a second, downstream semantic mismatch: the existing curved-parent treatment path recognizes a bore wall through `through_wall` lineage, whereas the pocket constructor labels its wall `blind_wall`. Even after operand adaptation, the current curved-rim route would need an explicit admitted wall class and a certificate that the opening-rim edit is disjoint from the pocket floor.

No geometric invalidity has been demonstrated. The current public API never reaches rim selection or its geometric certificates for this witness.

## Options for resuming

1. Add a general adapter from the blind-pocket `NurbsBody` and its boundary lineage to the existing native edge-treatment operand, preserving parent identities and all boundary-region mappings. Do not infer edge identity from fixture coordinates.
2. Admit `blind_wall` as a curved-rim class only after the resolver can identify the complete circular opening chain from topology and lineage, and the construction certifies preservation of the floor and all unaffected interfaces.
3. If the persistent native-history contract cannot represent the composed pocket-and-treatment result, obtain an explicit architecture decision before changing that contract.

Do not describe the opening-rim treatment as supported until a generated class, a near-miss refusal, exact interface checks, and an independent geometry oracle pass. No production code was changed in this investigation.
