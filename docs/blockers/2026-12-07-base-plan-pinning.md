# Blocker: pinning cap edits to the base body's plan (decision A)

Date: 2026-12-07 (overnight mission). Status: open, needs a construction
change (likely the reparametrization the owner paused on 2026-12-06).

## What was tried

1. 2026-12-06: apply the cap treatments only on the base body's plan (the
   first ring plan whose untreated body is valid). Refused valid cases:
   owner part with chamfer 1 mm on the outline + fillet 2 mm on the spline
   (`cap_treatment_uncertified_cell` on the base plan, both orders) and
   corpus gen17 (`cap_treatment_weights_changed`).
2. 2026-12-07: same, after the corner preference of lot C1 changed the
   plans. gen17 and every suite pass, but the owner part still fails on the
   base plan in both orders (the 3D certificate refuses a cell; a later
   plan variant certifies).

## Obstruction

The base plan's patches between the spline and the outline do not admit
both treatments with the current interior extension (Coons blend of the
boundary displacements + localized height). This is the same family as
the paused "large facing treatments in one block" item: the block width is
fixed by the base plan and the linear blend folds or cannot be certified.

### Exact status (2026-12-07, after the native operator generalization)

The certificate now distinguishes a proven fold from an incomplete proof
(`jacobian3::Verdict`: an exact negative value of the Jacobian at a
rational point, or `Inconclusive`; refusal codes `*_cell_folds` and
`*_cell_inconclusive`). The native operator (`edit_cap`, which composes
treatments of one cap on the parents' current maps) gives, on the owner's
base plan:

| Request | Verdict |
|---|---|
| fillet 2 mm spline alone | certified (embedded) |
| chamfer 1 mm outline alone | certified (embedded) |
| fillet 2 mm spline + chamfer 1 mm outline, either order | **fold proven** (`native_cap_cell_folds`): parent `patch1`, cell w in [11/12, 1], floating minimum -0.049 at (0.4, 0.975, 1), i.e. at the cap just inside the spline's fillet contact rail |
| fillet 2 mm spline + chamfer 6 mm outline | fold proven |
| chamfer 3 mm outline alone | fold proven |

So the base partition's interior extension really folds (it is not a
certificate weakness, deeper subdivision does not change it): the first
option below (change the interior field: local knots and a displacement
field with a narrower support) is the one that can help; a stronger
certificate cannot.

## What is done instead (no silent re-partition)

`native_body_capped_reported` tries the base plan first and reports whether
the treated body is on it; `SectionHistory::on_base_plan` exposes it; the
plugin result carries `"edit_kind": "embedded" | "repartitioned"`. Owner
part: fillet 2 mm alone is `embedded`; chamfer 1 mm + fillet 2 mm is
`repartitioned`.

## Options for the owner

- Accept reported re-partitions as an intermediate state (current).
- Improve the interior extension on the base plan (displacement localized
  near each contour by exact knot insertion, interior controls optimized
  for the minimal Jacobian): the reparametrization work already paused.
- Refuse edits that need a re-partition (strict decision A): the owner
  part's mixed case would then be refused.
