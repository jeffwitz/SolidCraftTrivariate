# Cap through-cut on a prepared native operand

Kind: Capability. Active specification. Code:
`src/embedded_edge_edit/profile_cut.rs` (`cut_through_cap`, `CapThroughCut`),
`history::rebase`; host route in
`plugins/solidcraft-trivariate/src/face_extrude.rs` (`EmbeddedThroughCut`).
Tests: `tests/embedded_profile_cut.rs`.

## Admitted class

A prepared operand (`embedded_nurbs_operand_v1`) whose source is a
`sketch_layers_v2` section, possibly with recorded edge treatments, and a
closed planar profile (rational Bézier spans, one stable host entity per
span) drawn on its top or bottom cap and cut through the whole height.

## Construction

1. The profile is mapped to the world frame and quantized to `QUANTUM`.
2. Joints that the host curve has tangent within one quantum (between
   polynomial spans of degree at least 3 with unit weights) are made
   exactly tangent: the tangent slope becomes the simplest rational within
   `APPROX / (2 L)` and the two inner controls move to `P - a v`, `P + b v`
   on the quantum grid. Each moves by at most `APPROX / 2 + |v| / 2` (below
   `APPROX`), and the curve by no more than its controls. Without this step
   quantization leaves a spurious crease at every joint, which the kernel
   then tries to treat as a sharp edge.
3. The profile becomes a new full-height `remove` operation (NURBS
   entities with integer homogeneous controls) of the section recipe
   recovered from `source_model`. The section is rebuilt, prepared with the
   operand's policy, and every recorded edge treatment is replayed in order
   on the new parents (`rebase`). Treatments address design-face pairs,
   which the new operation does not rename.

Exactness: exact on the quantized, tangency-restored profile; the profile
itself is a certified approximation of the host curve within `APPROX`.

## Refusals (input unchanged)

- not a prepared operand, or a curved-lip history (`OperandNotNative`,
  `UnsupportedEdgeClass`);
- a frame that is not the top or bottom cap, or a depth below the height
  (blind cut not implemented);
- a profile that is not admissible in the section (crosses a contour,
  curved-section construction refused): `InteractionWithFeature`;
- an existing treatment that cannot be rebuilt on the new partition: the
  refusal names it, for example `existing treatment 1 of 1 (fillet 1 mm)
  cannot be rebuilt on the new section: ... ContactOutsideFold`.

## Host

The cut result is inserted as a new import after the driving sketch and the
previous body is removed: SolidCraft refuses `timeline.edit` on an import
that a sketch is attached to.

## Known limits

- Re-planning changes the fold capacity at vertices: on the L profile a
  1 mm reentrant fillet fits the 2-block section but not the 70-block
  section with the hole (capacity between 1/2 and 1 mm). Reentrant
  capacity comes from the preparation templates, not from the planner
  supports (a reentrant support was tried and gave 1/8 mm).
- Edge treatments after the cut need the host to edit an import whose face
  carries the driving sketch; the host refuses that edit today.
- About 30 s or more in Wasm for a 70-block result: use a package and a
  profile with a larger guest ceiling (`GUEST_MS=120000`).
- Not yet: seeded generator and invariance tests (AGENTS 2.3, 2.4).
