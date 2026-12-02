# Fixed-contact-knot reentrant chamfer blocker

## Scope and base

This blocker is for the unmerged capability branch
`codex/fix-reentrant-chamfer`, based on `c95d74d`. The moving-contact-knot
candidate at `46e468a` fixes the small reentrant cases but violates the
existing replacement contract: chamfer-to-fillet replacement changes the
prepared knot vector in three unchanged tests.

## Attempts and evidence

1. **Request-derived contact knots.** The candidate at `46e468a` uses physical
   setback fractions for chamfers and tangent-derivative ratios for fillets.
   Its six-edge L-prism matrix passes, but the complete
   `embedded_edge_operations` run reproduces knot-vector changes in
   `fifty_perforated_plates_support_three_edges_and_replacement_without_parent_growth`,
   `named_perforated_plate_exports_the_complete_parent_preserving_workflow`,
   and `native_t2_treats_all_four_corners_and_replays_the_same_five_parents`.
   The changed values are 23/24 and 25/24 for a representative chamfer versus
   1/2 and 3/2 for its fillet replacement.
2. **Fixed contacts at 1/2 and 3/2.** A follow-up restores the same contact
   knots for both operations. Symmetric chamfers split at the chord midpoint;
   asymmetric chamfers place the join at the intersection of the contact chord
   and the line from the inner crease control to the crease. The central crease
   knot is retained on every result to keep one replacement basis. The 50-case
   local folded-parent suite passes, but
   `vertical_edge_operation_sweep_t2` fails on the reentrant L edge at 1/8 mm
   with `CertificateNegative`. The strict witness is at the outer contact
   corner of span `[1, 3/2] × [0, 1] × [0, 1]`; the spatial certificate reports
   determinant upper bound `-0.2075617283947361`.
3. **Fixed contacts with exact central-knot removal.** Restoring the existing
   optional knot-removal optimization does not repair the fixed-knot size
   sweep: `vertical_edge_size_matrix_requires_small_operations_to_be_admitted`
   fails on a reentrant L chamfer at 1/4 mm with `CertificateNegative` and
   bound `-0.29012345678979456`. On the asymmetric replacement workflow,
   `native_t2_treats_all_four_corners_and_replays_the_same_five_parents` then
   fails because the C0 chamfer retains the crease while the C1 fillet removes
   it.

## Current checkpoint

The fixed-knot candidate retains the crease in all outcomes. On that exact
working tree:

- `cargo fmt --all -- --check` passes.
- `cargo test --release --locked --offline --test nurbs_fold_edit` passes
  (5 tests; 7.31 seconds executing after a 2 minute 43 second release build).
- `native_t2_treats_all_four_corners_and_replays_the_same_five_parents` passes
  (14.86 seconds), and
  `named_perforated_plate_exports_the_complete_parent_preserving_workflow`
  passes (29.31 seconds).
- `fifty_perforated_plates_support_three_edges_and_replacement_without_parent_growth`
  was interrupted by the coordinator after 6 minutes 42 seconds of continuous
  CPU use; it has no test result.
- `vertical_edge_operation_sweep_t2` still fails on the reentrant L-prism at
  1/8 mm with the strict negative Jacobian witness above. The failure is a
  geometry rejection, not a replacement assertion.

The candidate therefore repairs the two confirmed replacement workflows, but
the required generated replacement workflow remains unverified and the
reentrant small-chamfer construction remains invalid. It is not ready to
merge. The full affected test files and `make check-integration` were not run
on this blocked candidate; the reduced sweep is already red.

## Why the specified segment parameter is insufficient

For a degree-two polynomial segment with controls `P0`, `M = P0 + λ(P1-P0)`
and `P1`, where `0 < λ < 1`, the endpoint derivative at `P1` is
`2(1-λ)(P1-P0)`. Positive rational weights only multiply this by a positive
factor. Its direction is therefore fixed by the exact contact chord for every
permitted `λ`. With the inner row unchanged, the cross-row vector at that
contact is fixed as well. The reported negative corner determinant cannot be
made positive by choosing another such `λ`. Moving the join along the chord
also leaves that tangent direction unchanged.

## Obstruction and choices

The two useful routes currently conflict:

- moving the contact knots fixes the geometry but breaks replacement;
- fixed contact knots preserve one basis but produce a strict negative
  Jacobian on the reentrant witness.

Continuing requires a product/geometry choice: either authorize an
operation-independent contact basis other than 1/2 and 3/2, or authorize a
construction that changes the interior-to-exterior map while preserving the
protected interface maps and the requested boundary geometry. Neither change
is part of the current instructions. Do not waive the negative certificate,
change the three replacement tests, or merge this candidate into `main` until
the obstruction is resolved.

## Reproduction

On the current fixed-knot candidate, run:

```sh
cargo test --release --locked --offline --test embedded_edge_operations \
  vertical_edge_operation_sweep_t2 -- --exact
```

The test intentionally requires acceptance for admitted small sizes and fails
on the certificate witness above. The full T3 sweep, `make
check-integration`, and full `embedded_edge_operations` file were not run on
this blocked candidate.
