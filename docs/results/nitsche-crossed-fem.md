# Symmetric weighted Nitsche on the full crossed part

[Protocol](nitsche-crossed-fem-protocol.md) `6ddd123b` ·
[Implementation](../../scripts/experiments/collar_fem/nitsche.py) `31d009f9` ·
[Metrics](nitsche-crossed-fem/metrics.json) · [Raw profiles](nitsche-crossed-fem/curves.npz)

## Controlled change

Keep the [previous side collar](collar-crossed-fem.md) on the rounded
bridge. No remapping, new volume, background field or change in clamp,
pressure, material, basis, stations or face integration. The retained
region A includes the crossing, blind end and upper round. B is the
reconstructed front strip. These are **not** the names of the two probe
planes. Coupling occurs on the rear and cap planes. Both probe planes
were known; neither P5 displacements nor stresses enter the solve. One
part only. The archived spring results and failures stand.

Use the normal n pointing from A to B (−Y for the rear, −Z for the cap),
the displacement jump `j(u) = u_A − u_B`, and the mean traction
`t(u) = w_A σ_A(u)n + w_B σ_B(u)n`. Use the **same normal** for both
stresses. Add this form to the separate bulk forms:

```
∫Γ [ −t(u)·j(v) − t(v)·j(u) + γ C j(u)·j(v) ] dS.
```

The first term cancels the interface work from integration by parts for
an exact continuous solution with balanced traction. The transpose restores
symmetry; the last term controls the jump. This is not strong displacement
identification. Even a single numerical flux does not make the two actual
stress traces equal. We evaluate those separately. The matched spring
control drops only the first two terms, retaining exactly the γ=2 jump
matrix. The previous ×500 and ×5000 factors had a different normalization.

### Discrete weights

For each touching element use the same physical gradient, elasticity and
volume rule as the solve. Compute the largest generalized eigenvalue C_i of
integrated squared traction versus elastic energy on the full rational cubic
Bernstein element, projecting out three rigid translations and rotations
about the element control centroid. Include every tied face portion of an
element together to avoid using its energy twice. We use the measured
surface quadrature weights from the retained elements on **both** sides.
Set `C = 1/(1/C_A+1/C_B)`, `w_i = C/C_i`. These weights sum to one.
For positive constants the pointwise Cauchy inequality gives
`|t|²/C ≤ |σ_A n|²/C_A + |σ_B n|²/C_B`. Summed with the face rule this
is bounded by the discrete bulk form in exact arithmetic. Young's inequality
then leaves a positive bound for γ > 1, provided the bulk null modes are
controlled. The computed constants are floating point, not certified trace
bounds. Nor does this argument certify integration at singular maps or
convergence of quadrature over nonmatching faces. We require an actual SPD
factorization with no perturbed pivots.

External half-work is the bulk strain energy plus the **signed** interface
contribution `−∫t(u)·j(u) + γ/2 ∫C|j(u)|²`. Only the latter summand is
necessarily nonnegative. Compliance, profile errors and stress jumps are
separate gates. Interior 4×4 face samples are not continuous extrema.

## Results: not qualified

![Two tip windows on both primary profiles](nitsche-crossed-fem/tips.png)

The coarse calculation uses 56,148 free components, all fine variants
93,612. Same 995,340-component P5 reference (1.89434086 N mm). Errors
below are relative discrete L² von Mises (%) at 0.5 mm. Position is the
Euclidean distance between sampled maxima, not a continuous extremum.

| Method | Bulk / tie order | Half-work N mm | Error % | A | B | B peak error % | B position mm |
|---|---|---:|---:|---:|---:|---:|---:|
| Previous constant penalty ×500 | 9/20 | 1.861846 | −1.72 | 3.69 | 6.18 | 1.49 | 1.013 |
| Nitsche coarse γ=2 | 6/14 | 1.688185 | −10.88 | 23.41 | 23.68 | 12.42 | 42.128, wrong end |
| Nitsche fine γ=2 | 6/14 | 1.865326 | −1.53 | 3.34 | 4.55 | 4.64 | 1.013 |
| **Nitsche fine γ=2** | **9/20** | **1.864680** | **−1.57** | **3.39** | **4.62** | **5.038** | **0.405** |
| Nitsche fine γ=20 | 9/20 | 1.860992 | −1.76 | 3.75 | 6.70 | 1.15 | 1.013 |
| Matched springs only γ=2 | 9/20 | 1.866108 | −1.49 | 3.38 | 4.41 | 4.38 | 1.013 |

Only the last row isolates removal of the traction terms at the primary
stabilization. Its profile errors are slightly **lower**. The improvement
relative to the old constant penalty cannot be credited to consistency
alone. No fitted run passes all gates. No thresholds changed.

| Primary line | VM % | Tensor % | P5 → trial MPa | Peak error % | Position mm |
|---|---:|---:|---|---:|---:|
| A 0.5 | 3.386 | 5.34 | 6.593 → 6.475 | 1.79 | 0.105 right |
| B 0.5 | 4.619 | 7.37 | 6.472 → 6.146 | **5.038** | 0.405 left |
| A 1 | 3.001 | 5.26 | 4.969 → 4.945 | 0.47 | 0.062, reference unresolved |
| B 1 | 3.867 | 8.24 | 4.801 → 4.814 | 0.28 | 0.107 left |

All 8,896 probe positions match within 2e−13 mm. Primary free residual
1.75e−12, imbalance 8.76e−14. Volume and load area pass. Primary bulk
1.864323, consistency −0.000700, stabilization +0.001057 N mm. The
retained traction weight ranges from 0.281 to 0.946 and C from 109794
to 285941 MPa/mm. No pivot perturbations. Energy misses the 1% gate.

The fine quadrature change passes the specified half-work (0.0346%) and
VM (at most 0.964%) checks, but **not a stable peak location**. On B at
0.5 mm, zero-based stations 2196 and 2223 are 1.400 mm apart. Their
values are 6.164 and 6.172 MPa at 6/14, 6.146 and 6.129 MPa at 9/20.
This near tie reverses the winner. The γ change shifts half-work by
0.1977% but B VM by 3.393% (limit 2%): sensitivity fails.

### Raw jump maxima, primary (MPa)

| Interface | Tensor | Traction |
|---|---:|---:|
| Smooth inner angular | 8.14e−11 | 6.40e−11 |
| Radial | 2.08e−12 | 1.65e−12 |
| Depth | 1.55e−12 | 6.29e−13 |
| Fitted tips | 1.238 | 1.004 |
| Sketch joins | 0.744 | 0.603 |
| Outer angular | 2.746 | 2.231 |
| Rear tie | 4.359 | 1.459 |
| Cap tie | 2.711 | 2.167 |
| Old retained | 234.9 | 185.9 |
| New retained knots | 5.87e−12 | 2.68e−12 |

Maximum component gaps at rear and cap are 1.469e−5 and 5.427e−6 mm,
above 1e−7 mm. The same retained interface index 214 (charts 101–115)
still dominates. Its jump is not a physical stress prediction.

### Supplementary quadrature audit

[Counts and areas](nitsche-crossed-fem/coverage.json) · [Code](../../scripts/experiments/collar_fem/trace_coverage.py)

![Rear collar face quadrature weights](nitsche-crossed-fem/coverage.png)

This diagnostic was added after the two sampled-element counts differed,
not used to choose a solve. Compare each actual collar face's integrated
area with the sum of retained quadrature weights falling inside it. The
planar polynomial face Jacobian has constant sign and degree at most five
in each direction, so a 3×3 Gauss rule suffices for its area in exact
arithmetic. Differences below are floating point. The rear total agrees
(3520.305 mm²), but 18/372 faces at order 14 and 8/372 at order 20 get
no samples, representing 37.874 and 8.907 mm². The sum of absolute area
differences divided by total area is 7.90% and 5.55%, respectively. At
order 20 the maximum assigned/actual ratio is 2.54. All 44 cap faces
receive samples at both orders. Unsampled does not mean uncoupled DOFs:
splines have overlapping support. This is not a bound on solution error
or proof that missing samples explain the peak change. The same limitation
applies to the previous penalty using this integration rule. Next test an
interface overlay or local integration subdividing at both trace meshes,
keeping this geometry and a matched spring control. Do not tune γ to P5.

## Replay

Use the [previous replay environment and unpack commands](collar-crossed-fem.md#reproduction)
through `out="$HOME/results"` inclusive. In `scripts/experiments/collar_fem`:

```bash
/usr/bin/python3 -m unittest -v test_nitsche test_cross test_ladder
/usr/bin/python3 nitsche.py "$out"
/usr/bin/python3 assess_nitsche.py "$out"
/usr/bin/python3 trace_coverage.py "$out"
/usr/bin/python3 map_coverage.py "$out"
```

Ten targeted tests passed on `31d009f9`, including affine tractions on
both orientations, the nonzero jump sign, scaling and reversed normal
refusal. No production integration, default change or multi-design claim.
