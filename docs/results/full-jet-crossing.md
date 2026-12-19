# Complete bevelled crossing: global fitted first jets vs immersed THB

[Protocol](full-jet-crossing-protocol.md) · [Scripts and replay](../../scripts/experiments/full_jet/README.md) · [Raw stresses](full-jet-crossing/stresses.npz) · [Metrics](full-jet-crossing/metrics.json) · [Reference](opening-bevel-fit.md) · [Stop note](../blockers/2026-12-19-full-jet-crossing.md)

**Geometry replay passes; the global fitted C¹ solution fails accuracy.**
The direct eight-column augmentation failed exact independence before
assembly. The second freeze retained the entire span, eliminating duplicates.
Both quadratures of that space pass the algebraic, resultant, geometric,
interface and order checks, but fail energy and all four line tests. Retain
the archived immersed control for this load. Not a comparison at equal cost.

## Which solid and which basis?

Claim on `d9189bb0`, freezes `03bc6abb` and `56fdd361` before mechanical
measurement. Known SolidCraft `Ouverture-chanfrein-025.sc`, companion
`5d015001…`, through and blind 40 mm spline cuts, outside R2, complete front
opening 0.25 × 0.25 mm bevel. [Native audit](full-jet-crossing/audit.json)
replayed all three edits. The newly exported STEP matches the file used for
the published independent STEP FEM except for the FILE_NAME timestamp.
Rebuilding the [retiled analysis copy](retiled-hybrid.md) gave byte-identical
`feature.json` and `auto.json`: 105 parents, 990 cells, 2190 contacts.
Original CAD history unchanged. No oblique replacement in this solve. The
working boundary is the stored approximation, not the ideal tools. The
[earlier before/after check](opening-bevel-fit/material.json) resolves the
2.79592 mm³ removed by the bevel; the global volume gate alone cannot.
No new certification of global injectivity or host agreement is claimed.

Each cell carries a physical tricubic polynomial, pulled back by its native
rational map. On 252 contacts not identified as coordinate planes, require
the **same polynomial**, a stronger requirement than equal first jets.
This gives 738 polynomial regions. Across the remaining 1938 fragments,
require equality of the two bicubic traces (value and transverse derivative)
using the 16 tensor Hermite functionals for each. Repeated planes between
the same two regions give 1772 distinct constraints of this form. Rational
elimination checks all constraints, not just quadrature samples. The axis
frame is that of this export. The 9608 scalar modes reproduce all ten
physical P2 monomials exactly. Fixing the base trace on 230 faces leaves
8700, reproducing the four clamp-compatible P2 monomials. Before numeric
extraction the checks use rational arithmetic; double precision thereafter.

The [25-cell ring](../capabilities/c1-exterior-jets.md) supplies eight
compact functions. They do not distinguish the two sides of the changed
core split; their physical pieces also satisfy the contacts of the stored
partition. Four masked axial modes already satisfy Q3 on every cell. The
other four have rank four in the coefficients with an axis exponent above
three. Thus direct addition is singular but the quotient has 8704 scalar
unknowns, 26112 elastic components. **Not** an assembly of 46 independent
modes per ring, nor a positive, general U-spline or fitted THB construction.
No Cartesian background mesh, MLS, Nitsche or stress recovery. The fields
are signed physical splines composed with the rational geometry; they are
not the original NURBS control basis.

Map classes unchanged: 890 regular, 96 protected edge and four sector cells.
For this space physical gradients are bounded polynomials on each bounded
piece, evaluated without inverting the parametric Jacobian, including at a
rail. Their stiffness integrands pull back with the determinant and are
integrable under the existing geometry contract. Interior Gauss determinants
were positive. Order agreement is not an integration certificate. Isotropic
70000 MPa, ν=0.33, base clamped, end force density (0,0,−1) MPa on 230
faces integrated at order 16. The resultant uses virtual work against
1−Z/H and is not an independent pointwise boundary traction test.

## Service results

P4/P5 are the archived NGSolve **mesh levels**. Reference scores were
already known. The 8896 positions and tensors were held out of extraction
and solve. Immersed THB and the earlier fitted trial are archived controls,
not reruns. THB used the original partition, not the ten interior retilings.
`A/B` are relative L² errors of raw von Mises along 0.5 mm offset lines.

| Field | Free | Half-work N mm | Error % | A / B % | Max sampled tensor jump MPa |
|---|---:|---:|---:|---:|---:|
| FEM P4 | 593046 | 1.893970 | 0.0271 | 0.357 / 0.354 | — |
| FEM P5 | 999087 | 1.894484 | reference | — | — |
| Immersed THB q6 | 65964 | 1.882918 | 0.610 | 0.487 / 0.630 | 2.56e−13 |
| Immersed THB q8 | 65970 | 1.882978 | 0.607 | 0.474 / 0.584 | 2.86e−13 |
| [Retiled rational q8](retiled-hybrid.md) | 33996 | 1.705240 | 9.989 | 39.354 / 40.676 | 20394 |
| Fitted jets [q10](full-jet-crossing/q10.json) | 26112 | 1.518769 | 19.832 | 45.875 / 34.329 | 5.49e−12 |
| Fitted jets [q14](full-jet-crossing/q14.json) | 26112 | 1.518769 | 19.832 | 45.875 / 34.329 | 5.44e−12 |

![Raw stresses on the two primary lines](full-jet-crossing/profiles.png)

| q14 probe | VM L² % | Tensor L² % | P5 / fitted peak MPa | Peak error % | Peak motion mm |
|---|---:|---:|---:|---:|---:|
| A 0.5 | 45.875 | 60.868 | 6.599 / 4.558 | 30.927 | 0.353 |
| B 0.5 | 34.329 | 48.710 | 6.475 / 5.435 | 16.057 | 41.471 (wrong end) |
| A 1 | 39.566 | 57.403 | 4.975 / 3.929 | 21.020 | 0.264 (reserved) |
| B 1 | 26.852 | 44.793 | 4.800 / 4.694 | 2.219 | 41.315 (diagnostic) |

At q14: volume 166926.194296 mm³, loaded area 3066.947842 mm²; P5
166926.294313 and 3066.957279. Residual 5.57e−12, imbalance 1.97e−12.
Both traces evaluated at 16 points per contact. Maximum position and
displacement gaps 4.16e−14 and 2.89e−18 mm; traction jump 3.34e−12 MPa.
Those maxima are samples, not bounds. q10 to q14 relative energy change
6.45e−11 and largest VM line change 6.79e−10. The incorrect field is stable
under this order change. Independent principal-stress readback agreed on
all eight line failures. No inference about continuum peaks, the actual
bevel lip, other loads or convergence under refinement.

[Post-score diagnostics](full-jet-crossing/support.log), not gates: at the
**same station** as the B 0.5 P5 maximum, the fitted stress is 3.136 MPa,
immersed 6.448 MPa. None of the 76 cells used for probe inversion carries
the four independent corrections on ten cells. The corrections can affect
these profiles only through the coupled solve. Two 44-cell regions each
share a single tricubic across a nodal x range of 58 mm near the entry.
This suggests excessive constraints and insufficient local resolution, not
a causal attribution to one interface. Excellent first-jet matching alone
does not validate this field. Do not select enrichment from the probe list.
