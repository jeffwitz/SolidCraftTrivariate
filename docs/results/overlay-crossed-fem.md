# Common integration of the two nonmatching planes

[Protocol](overlay-crossed-fem-protocol.md) `299307f6` ·
[Geometry capability](../capabilities/trace-overlay.md) `ee2237d1` ·
[Assembly and assessment](../../scripts/experiments/collar_fem/run_overlay.py) `1225b634` ·
[Metrics](overlay-crossed-fem/metrics.json) · [Profiles](overlay-crossed-fem/curves.npz)

## What changed

Repeat the [symmetric Nitsche study](nitsche-crossed-fem.md) on the same
complete rounded stock, two spline cuts, fitted side collar and old core.
Only the common-face integration changes, including in the spectral trace
constants. No change to the volumes, displacement functions, loads, clamp,
probe stations or P5 hashes. Still one previously known design, not a
held-out family. The old 4×4 raw jump diagnostic remains independent of the
assembly. No stress averaging. No background grid or THB.

The retained-side rule sampled the correct total area but not its partition
on the other mesh. Now split both projected cubic boundaries at extrema and
candidate crossings. Slice each overlapping pair into physical intervals,
use the actual curved graph limits, and pull common points back into both
maps. The method is numerical, not a proof of every clipped component.
A first coarse preflight refused three points on a rational strip: Newton
cycled. A bracketed fallback in its monotone coordinates recovered them;
the same position test remains mandatory. No point was discarded. This
case now runs in the regression suite. No mechanics results from the refusal.

## Coverage before interpretation

[Coarse 14](overlay-crossed-fem/coverage-124-14.json) · [Fine 14](overlay-crossed-fem/coverage-1488-14.json) ·
[Fine 20](overlay-crossed-fem/coverage-1488-20.json). On each input face
compare area and first moments with its own boundary integral. Relative L1
below is the sum of absolute area discrepancies divided by total area, not
an error estimate on the stiffness. All fine inputs covered on **both**
sides: 172 retained and 372 collar faces on the rear; 86 and 44 on the cap.

| Rear, collar side | Missing faces | Relative L1 | Worst relative face error |
|---|---:|---:|---:|
| Previous 14 | 18 | 7.90e−2 | 2.67 |
| Previous 20 | 8 | 5.55e−2 | 1.54 |
| Common 14 | 0 | 2.58e−9 | 1.11e−6 |
| Common 20 | 0 | 1.03e−10 | 1.69e−8 |

Both fine orders find 1,594 rear and 212 cap pairs. These are quadrature
groups, not new volume interfaces or design entities. At order 20 the new
rule uses 948,400 + 84,800 points, vs (172 + 86) × 400 previously. More
integration work, same DOFs. Spectral estimates depend on this quadrature;
coverage alone does not establish accuracy of stress, trace spectra or
singular stiffness. The numerical overlay requires audited plane frames and
the restricted cubic trace class. No new CAD tolerance or production route.

At quadrature orders 6/14 and 9/20, respectively, the new rule touches
663 adjacent fine cells in both runs. The extrema of the computed local
trace constants are 157307.206–480074.687 and 157307.204–480074.670 MPa/mm.
The previous rule touched 645 and 655 cells, and the corresponding maxima
were 15,242,567 and 4,741,040 MPa/mm. These are extrema on the two runs,
not a norm of per-element differences or a continuous spectral certificate.

## Mechanical comparison

**The primary fine run passes the profile, amplitude and localization gates
at both orders. The full method still fails.** Energy, old-face jumps, tie
gaps and sensitivity to stabilization remain outside the protocol. Retain
the previous failures as measured on their original rules.

![Same stations before and after common quadrature](overlay-crossed-fem/comparison.png)

Independent P5: 995,340 free components, 1.89434086 N mm. Coarse: 56,148
free components; fine: 93,612. Relative discrete L² von Mises errors in %
on the two half-mm lines; position is Euclidean distance to the P5 maximum
station, not a continuous maximum. All 8,896 stations evaluated directly.

| Method | Bulk / tie order | Half-work N mm | Error % | A | B | B peak error % | B position mm |
|---|---|---:|---:|---:|---:|---:|---:|
| Previous Nitsche γ=2 fine | 9/20 | 1.864680 | −1.566 | 3.386 | 4.619 | 5.038 | 0.405 |
| Common coarse γ=2 | 6/14 | 1.689899 | −10.792 | 23.469 | 24.698 | 13.272 | 42.128 wrong end |
| Common fine γ=2 | 6/14 | 1.865411 | −1.527 | 3.325 | 4.465 | 4.744 | 0.405 |
| **Common fine γ=2** | **9/20** | **1.864791** | **−1.560** | **3.363** | **4.590** | **4.921** | **0.405** |
| Common fine γ=20 | 9/20 | 1.861363 | −1.741 | 3.709 | 6.506 | 1.052 | 1.013 |
| Matched springs, γ=2 | 9/20 | 1.866303 | −1.480 | 3.353 | 4.355 | 4.671 | 1.013 |

[Stabilization comparison](overlay-crossed-fem/tips.png). Neither stronger
stabilization nor the matched spring-only control passes localization. The
latter still has slightly lower primary VM errors, not better localization.
The coarse-to-fine change includes actual refinement, but the row-to-row
comparison with prior Nitsche at fixed level changes only integration.

| Primary line | VM % | Full tensor % | P5 → trial MPa | Peak error % | Distance mm |
|---|---:|---:|---|---:|---:|
| A 0.5 | 3.363 | 5.300 | 6.593 → 6.475 | 1.789 | 0.105 right |
| B 0.5 | 4.590 | 7.346 | 6.472 → 6.153 | 4.921 | 0.405 left |
| A 1 | 2.994 | 5.194 | 4.969 → 4.947 | 0.442 | 0.062 reference unresolved |
| B 1 | 3.761 | 8.337 | 4.801 → 4.835 | 0.707 | 0.264 left |

At γ=2 changing both rules from 6/14 to 9/20 changes energy by 0.0332%
and VM by at most 0.1805% (previously 0.964%). Both now select B station
2196, zero-based; previously 2223 then 2196, a 1.400 mm switch. P5 selects
2204. At 2196 versus 2223 the two trials give 6.165 vs 6.124 and 6.153 vs
6.111 MPa. This is two-order agreement only. Changing γ to 20 selects 2223
again and changes B VM by 3.172% (limit 2%) despite a 0.184% energy change.

Primary bulk energy 1.864509, signed consistency −0.000706, stabilization
+0.000989 N mm. Relative free residual 1.72e−12 and imbalance 6.32e−14.
Volumes, loaded areas, retained sizes, total cell counts and free DOFs match
the previous five runs. Maximum coordinate difference at assembly points
1.79e−11 mm, probe discrepancy 1.14e−13 mm. No geometry-only argument
can guarantee mechanical trace continuity.

## Interface checks

Primary raw tensor and traction jump maxima (MPa), **same** 4×4 face samples
as before. Maximum component displacement gap on the two ties (mm). No
smoothing. No claim these are continuous maxima.

| Contact | Tensor | Traction | Gap |
|---|---:|---:|---:|
| Smooth inner angular | 8.14e-11 | 6.398e-11 | — |
| Depth | 2.535e-12 | 1.009e-12 | — |
| Radial | 2.218e-12 | 1.696e-12 | — |
| Fitted tips | 1.158 | 0.9368 | — |
| Sketch joins | 0.8289 | 0.6719 | — |
| Outer angular | 2.848 | 2.284 | — |
| Rear tie | 4.316 | 1.458 | 1.475e−5 |
| Cap tie | 2.674 | 2.151 | 5.436e−6 |
| Original retained seams | 233.1 | 184.5 | — |
| New retained knots | 5.337e-12 | 2.235e-12 | — |

The worst retained index remains 214 (101–115), not a new integration
boundary. The [supplementary check](overlay-crossed-fem/pairs.json) at the
largest-weight interior point of every intersecting pair gives tensor and
traction maxima **8.455 and 3.098 MPa** on 1,594 rear pairs, 1.186 and
0.981 MPa on 212 cap pairs. These different sample sets must not be used
as a before/after comparison. Both reject. The reasonable next experiment
is to rebuild the retained projected-tip region and extend the fitted
layers into the crossing, keeping this rule and both sets of diagnostics.
No automatic change of solver or manufacturing geometry.

## Reproduction

Use the [previous unpack and environment steps](collar-crossed-fem.md#reproduction)
through `out="$HOME/results"` inclusive, then from `scripts/experiments/collar_fem`:

```bash
/usr/bin/python3 -m unittest -v test_overlay test_nitsche test_cross test_ladder
/usr/bin/python3 run_overlay.py "$out"
/usr/bin/python3 assess_overlay.py "$out"
/usr/bin/python3 overlay_plot.py "$out"
```

Fourteen targeted tests passed at `1225b634`. The plot-only change
`21cc1f82` shares the old station windows. The files include the measured
curves, not the full displacement vectors; the solve regenerates them.
