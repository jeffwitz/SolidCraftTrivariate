# Blind floor under a periodic cubic spline

A 36 × 24 × 16 mm extruded rectangle carries a top sketch with periodic
fit points (10,12), (13,7), (20,6), (25,10), (24,15), (17,18) and (12,16).
The through opening is a closed native body. A 4 mm pocket on the same
untouched stock returns `section_patches_no_ring_plan`. The host retained
both the body and the timeline. A separate four-point spline succeeded.

The [reproducer](../../tests/regressions/section_patches/seven-span-pocket.json)
uses the stored controls from the through opening and changes only the
material interval to [12,16]. Run
`cargo test --release --locked --offline --test native_spline_profile_cut seven_span_floor`.

- The ring path reports `curved_skeleton_coefficient_overflow` first. The
  common-denominator Coons net cannot be encoded in i64 after removing its
  common factor. Exact midpoint splits on each of the seven source spans
  in turn and on all seven together failed to recover a ring plan.
- The alternative conforming partition returns
  `section_patches_uncertified_patch`. This does not establish a fold.
  The two routes have different first failures. Neither proves
  nonrepresentability of the requested solid.

A next candidate is an independent partition under the floor with exact
partial interfaces to the outer ring. Keep the original walls, compare
the occupied volume with one quarter of the through removal, and require
the usual incidence and Jacobian checks. No change of tolerance or storage
format is proposed. A change to either would need a separate owner decision.

The standalone `build` command uses another builder. Its first inventory
run counted this new negative case as a positive standalone recipe and
returned `curved_skeleton_two_sided_curved_loop_unsupported`. The corpus
records that refusal explicitly to check output preservation. This adds
one negative check to the 251 existing cases and no successful pocket.
