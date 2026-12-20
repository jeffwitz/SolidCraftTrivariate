# Crossed spline cuts under pressure: face-graded THB on curved hexes

**Claim, C5-P only.** The new level T (called L3 in the figures) reduces
all eight sampled von Mises profile differences from L2; the four reserved
lines pass the transfer gate. **The local goal and the comparison with both
immersed controls fail.** B's primary peak misses its position target. A
misses both control profile values. The fitted field is much larger. This
is not an equal-cost win, a U-spline result, a fatigue qualification or a
change to the production solver.

[Protocol `8810e4be`](recipe-turn-thb-protocol.md) · [L0–L2](recipe-field.md) ·
[replay](../../scripts/experiments/recipe_field/README.md#additional-face-graded-level-t-gauss-4-and-6) ·
[metrics and gates](recipe-turn-thb/metrics.json) · [mask](recipe-turn-thb/plan.json) ·
[displacements and levels](recipe-turn-thb/Tq6.npz) · [fitted tensors](recipe-turn-thb/stresses.npz) ·
[reserved positions and reference tensors](recipe-turn-thb/control.npz).

![Field spans on the two cuts and one-sided wall stresses](recipe-turn-thb/walls.png)

The stock is hidden **only for display**. The solve includes the complete
[J3-R geometry](recipe-cross-web.md): 6,574 curved hexes, both spline cuts,
blind end, R2 stock fillet and 0.25 mm entrance bevel. No prism, tetrahedron,
immersed stiffness, changed CAD or Q2 geometry interpolation. Base fully
clamped; inward 1 MPa on the planar top only. E = 70,000 MPa, ν = 0.33.
This is not the uniform travel experiment U. Surface colors are one-sided
stress at 16×16 display tile centers per face, clipped at 8 MPa. No averaging
across cells. Neither the colors nor the interior probes bound a wall peak.

## Refinement and verification

- Retain the affine-complete quadratic THB space from the pressure pilot,
  including its geometry correction. L1 marked wall macros. L2 ranked
  their incident traction jumps. For T, rank only L2 through/lateral wall
  faces by the larger sum of four normal turns along their two midlines.
  68 reached 15°; 48 were promoted. Enforce a maximum one-level difference
  across faces by raising 257 additional macros to L1 and 76 to L2. This
  closure and the turn rule are **one** intervention, not an ablation.
  No profile locations, FEM stresses or immersed coefficients select knots.
- 5,442 / 896 / 188 / 48 macros at levels 0/1/2/3. 49,218 field spans, not
  new CAD cells. Full L3 would have 14,599,923 free components. The same
  mask was used at both Gauss orders; both solves were global. Simple knots
  inside macros do not enforce C1 across the 18,354 original interfaces.
- [Transfer audit](recipe-turn-thb/audit.json): zero discrepancies in
  `B_T P = B_L2` over 292,886 coefficient rows. All 7,992 vertex values,
  hence the lift, and the zero clamp are preserved. Face extraction
  coincides after orientation. Maximum sampled displacement gap <5e−18 mm;
  maximum affine defect <8e−13. No inverted quadrature sample or failed
  positive-definite factorization. Regularity of the **maps** comes from
  J3-R; matching displacement traces and bounded inverse derivatives give
  a conforming H¹ field here, not continuous stress.
- q6: integrated volume 166926.145551 mm³, loaded area 3066.947011 mm²,
  force −3066.947011 N and reaction +3066.947011 N along z. Both orders:
  relative imbalance <3e−14, relative residual <3e−13. Energy changes by
  0.00000438% between q4 and q6. Maximum VM profile change <0.000057%
  across the eight lines. These are quadrature checks, not error bounds.

## Mechanical comparison

Percentages are differences to the numerical P5 FEM (not exact errors).
P4 and P5 denote mesh levels, not polynomial orders. The two FEM and
native immersed results use the earlier design representation. The B-rep
arm is SolidCore rebuilt from the sketches, direct 1 µm triangulation plus
surface flux (`b448e112`), **not** binary quadrature. Domain differences
and reference discretization do not vanish because the energies are close.

| Method | Free components | Energy N mm | Difference % | Elapsed s |
|---|---:|---:|---:|---:|
| FEM P5 |999087|1.894484|—|—|
| FEM P4 |593046|1.893970|0.0271|—|
| Native immersed q8 |65970|1.882978|0.6073|40.63|
| B-rep immersed |65976|1.882947|0.6090|36.59|
| Fitted L0 q6 |168765|1.891999|0.13115|50.08|
| Fitted L1 q4 |216195|1.893774|0.03747|64.20|
| Fitted L2 q6 |258411|1.894339|0.00761|120.47|
| Fitted T q4 |375660|1.894916|0.02281|222.01|
| **Fitted T q6** |**375660**|**1.894916**|**0.02282**|**372.39**|

T moves from below to above P5; its energy difference is **larger** than
L2's, still below the P4–P5 spread. Neither is evidence of a continuum
bound. Single-run fitted times include loading, extraction, assembly,
factorization and solution; exclude CAD generation, earlier levels, jump
indicators and profile readers. Timings are descriptive, not a simultaneous
matched benchmark. q4 and q6 took 160.06/308.47 s for assembly, 52.15/54.08 s
for factorization and solve. Peak RSS 10,135,452/10,131,432 KiB. Historical
immersed timings have different preparation boundaries. No speed claim.

### Eight unshifted profiles

A/B, already exposed, are at y = −19.4705 / −14 mm. C/D are the frozen
quarter and three-quarter planes at y = −18.102875 / −15.367625 mm. The
0.75 mm coordinates interpolate the original 0.5 and 1 mm coordinates at
each ordinal. **No stress interpolation**: P4/P5, q8 and B-rep rereads
first recovered all original tensors with zero observed discrepancy. L2
agreed within 3.14e−13 MPa. All 17,792 physical positions had one numerical
inverse (78 macros, worst residual 8.13e−14 mm). This holds out locations,
not a different part. Each entry is 100 × ‖VM − VM_P5‖₂ / ‖VM_P5‖₂ over
2,224 stations, no registration. P4–P5 spread is not an uncertainty bound.

| Line / mm | P4–P5 % | Native % | B-rep % | L2 q6 % | T q4 % | T q6 % |
|---|---:|---:|---:|---:|---:|---:|
| A / 0.50 |0.35745|0.47441|0.46869|0.65824|0.47454|0.47454|
| A / 1.00 |0.33930|0.48735|0.47750|1.44564|0.57181|0.57181|
| B / 0.50 |0.35363|0.58358|0.58066|0.66020|0.46136|0.46136|
| B / 1.00 |0.37403|0.66258|0.65269|1.50720|0.59886|0.59886|
| C / 0.50 |0.74157|0.76491|0.76942|0.72426|0.54549|0.54548|
| C / 0.75 |0.47731|0.71138|0.70407|0.87886|0.44790|0.44789|
| D / 0.50 |0.37356|0.51415|0.50632|0.68615|0.47632|0.47631|
| D / 0.75 |0.40192|0.56756|0.55418|0.87328|0.41394|0.41394|

![Errors to P5 and both competing local peaks](recipe-turn-thb/profiles.png)

- **Transfer passes**: T is closer than L2 on each C/D line, all P4–P5
  spreads <1%, all q4/q6 changes <0.5%. On six of eight lines T is also
  closer to P5 than both immersed fields. This count is descriptive, not
  a replacement for the frozen goals. On A at 0.5 mm the native difference
  is smaller by just 0.00013 percentage points; the gate still fails.
- **Local fails**: T improves all four A/B norms and passes the 0.1% energy
  test, but its A/B 0.5 mm maxima are 0.106 / 0.204 mm from P5; B exceeds
  0.15 mm. Peak values are 6.5661 / 6.4789 MPa vs P5 6.5994 / 6.4749 MPa.
  The full tensor differences are 0.9162 / 0.8820%, not the VM differences.
- **Peak counterexample**: D at 0.75 mm has the lowest T VM difference yet
  its global maximum is 41.536 mm from P5, as at L2. [Post-hoc split](recipe-turn-thb/lobes.json)
  at midrange x: P5 left/right maxima 5.39714 / 5.35836 MPa, T 5.39876 /
  5.41936. Both lobes exist, with local positions within 0.106 mm of P5,
  but their ranking flips. Both FEM levels and both immersed controls put
  the left one first. No repair, shift or relaxed gate.
- **Interfaces**: area-weighted traction-jump RMS at q6 goes from 0.06989
  to 0.05739 MPa (−17.9%); the worst sample from 8.637 to 8.213 MPa (−4.9%).
  q4 gives 0.05739 / 8.213 MPa too. Same worst pair 4021/4007 near the blind
  floor at (16.999,15,35.240) mm. 3×3 Gauss per finest common tile; tiles
  can change between levels. This is not a bound or a traction acceptance
  threshold. Continuous displacement does not remove this local jump.
- **Strong comparison fails** on A and on dimension: T requires 5.69×
  the native free count. Even the unrefined space exceeds both controls.
  [Why refinement alone cannot fix this](../blockers/2026-12-20-fitted-thb-dimension.md).
  Keep these maps, investigate a smaller starting space before considering
  further h levels. There is no geometric reason here to introduce prisms
  or tetrahedra, and no evidence here of a general method ranking.

Builder `2c0bed7a`; archived mask and control readers `57de2233`; scoring
`fe8cf374`; plotting `2af85f52`. Eleven targeted mechanical tests and Ruff
passed. `make check` and `make check-published-geometry` (255/255 replayed)
passed at `fe8cf374` in the detached validation checkout. The later plotting
and report commits do not change the solves. `turn_score.py --verify` on
the archived inputs reproduced the gate record.
