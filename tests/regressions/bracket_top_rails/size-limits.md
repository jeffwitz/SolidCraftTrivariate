# Matched bracket size-limit regression

## Scope and contract

This regression starts from `3cc9ae2` and uses the audited matched 36-block
filleted bracket in `tests/references/filleted-bracket.model.json`. It qualifies
the upper outer rails at a 7 mm inset and the upper concave circular return at
0.1 mm. The two outer rails are selected together, so their miter and elbow
transition are exercised. Every accepted result must preserve 36 logical
volumes, pass the transverse determinant certificate, retain positive rational weights,
preserve the source design, and export as one closed solid. For a round cap
the axial speed vanishes at the prescribed endpoint. The transverse
certificate applies to the remaining factor of the determinant. The top
source layer is 10 mm thick; depths equal to or greater than 10 mm must be
rejected without changing the input.

The outer elbow has a quadratic bridge row with successive scalar coordinates
`[0, 7, 14]` mm between the selected rail and the untouched inner circular edge.
Moving only the boundary control by 7 mm would collapse that row to
`[7, 7, 14]` mm. The native sweep advects its middle control halfway, to
10.5 mm. The resulting row `[7, 10.5, 14]` spans the shortened straight
boundary. The inner arc controls retain their original positions.

## Independent STEP oracle results

Open CASCADE through FreeCAD 26.3.0 re-imported each native STEP as one valid,
closed solid. The existing independent oracle checked analytic volume loss,
both sides of the rails/return and the miter, bore centers, and unchanged stock
extents. All probes passed (28 for the outer rails and 46 for the return).

| Edit | STEP volume loss (mm³) | Analytic loss (mm³) | Absolute difference (mm³) |
| --- | ---: | ---: | ---: |
| Outer 7 mm chamfer | 2580.666666666686 | 2580.6666666666665 | 1.95e-11 |
| Outer 7 mm fillet | 1123.8203795337176 | 1123.8203727117366 | 6.83e-6 |
| Inner return 0.1 mm chamfer | 0.45738568921296974 | 0.4573856891916461 | 2.13e-11 |
| Inner return 0.1 mm fillet | 0.19627472103820764 | 0.19627454900247562 | 1.72e-7 |

The existing oracle tolerance is `2e-5 mm³`; each measured discrepancy is
within it. The large outer edit does not intersect either bore: FreeCAD also
confirmed their centers remain void and the stock bounds do not change.

## Reproduction

From the repository root, build the four STEP outputs:

```sh
SCT_EDGE_TREATMENT_STEP_DIR=build/edge-treatment-size-limits \
  cargo test --offline --test edge_treatment_size_limits
```

Then run the independent oracle separately for the outer rails and inner
return. Copy the named outputs to the filenames expected by the oracle:

```sh
mkdir -p build/edge-treatment-size-limits/{outer,inner}
cp build/edge-treatment-size-limits/sharp.step build/edge-treatment-size-limits/outer/sharp.step
cp build/edge-treatment-size-limits/outer-top-chamfer.step build/edge-treatment-size-limits/outer/chamfer.step
cp build/edge-treatment-size-limits/outer-top-fillet.step build/edge-treatment-size-limits/outer/fillet.step
cp build/edge-treatment-size-limits/sharp.step build/edge-treatment-size-limits/inner/sharp.step
cp build/edge-treatment-size-limits/inner-top-chamfer.step build/edge-treatment-size-limits/inner/chamfer.step
cp build/edge-treatment-size-limits/inner-top-fillet.step build/edge-treatment-size-limits/inner/fillet.step
SCT_STEP_DIR=build/edge-treatment-size-limits/outer SCT_RADIUS_MM=7 SCT_RAIL=outer \
  QT_QPA_PLATFORM=offscreen freecadcmd tests/regressions/bracket_top_rails/step_oracle.py
SCT_STEP_DIR=build/edge-treatment-size-limits/inner SCT_RADIUS_MM=0.1 SCT_RAIL=inner-top \
  QT_QPA_PLATFORM=offscreen freecadcmd tests/regressions/bracket_top_rails/step_oracle.py
```

The Rust regression also checks rejection at 10 mm and 11 mm on the 10 mm top
layer for both operations and both selections. Each rejection returns
`cap sweep depth must fit strictly inside the top layer`; the original model
still passes `interchange::audit` afterward.
