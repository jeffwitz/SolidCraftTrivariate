# Through-turn refinement: independent mechanics and native collar feasibility

Claim on 68f9a604. [Freeze](periodic-turn-thb-protocol.md) 9c48a51c,
solver 8f40e2f6 before aspect 8, results 176a4580. [Equal-count addendum](periodic-turn-budget-protocol.md)
b979d5dc after those results, code d7ce83fe before aspect 6. The native
short collar result 3b4ef80e precedes the exploratory extension rule
c6b46d11. [Replay](../../scripts/experiments/periodic_turn/README.md).

**Through-turn plane stress passes the stated gates. Native coverage is
partial. There is no new 3D service result.** No geometry, CAD input,
[previous 3D failure](fitted-wall-thb.md) or operational solver changed.

## Move the gaps without adding unknowns

Both fields are C1, including across the gaps. A gap means that two coarse
angular intervals keep the original resolution. Compare two levels of wall
refinement with gaps centered at the tips (major axis) or one quarter-turn
away (minor axis). No change of geometry, outer data or load. Each has
1,912 free components. Gap center refers to the x or y axis for the circle.
Errors in percent: relative Frobenius L2 over the entire wall and maximum
relative error of the two raw tip yy stresses. No stress recovery.

| a/b | Wall, gap at tips | Wall, through tips | Tip, gap at tips | Tip, through tips |
|---:|---:|---:|---:|---:|
| 1 | 1.412 | 1.030 | 0.725 | 0.053 |
| 2 | 3.392 | 0.691 | 1.211 | 0.132 |
| 4 | **7.681** | 0.964 | 0.768 | 0.346 |
| 6 (new) | **12.312** | 1.616 | 0.923 | 0.608 |
| 8 | **17.039** | 2.430 | 2.811 | 0.857 |

Bold entries fail the absolute 5% gate. Both errors decrease in all five
comparisons. Previously seen blocked L2 scores were checked at both orders.
This isolates the effect of *where* to place the refinement in this family;
it is not a C0 vs C1 comparison, a Cartesian partition comparison, or a
comparison against immersed THB. The latter would need the same domain,
load and reference. Aspect 6 alone was unseen for this extra contrast.

![Equal count and standalone ladder](periodic-turn-thb/comparison.png)

## Periodic fitted ladder

The physical geometry is an uncut confocal annulus in plane stress, not
an infinite numerical domain. A Cartesian stress solution for the infinite
plate supplies the exact exterior displacement before projection. Unit
remote tension transverse to the major axis. The quarter coordinate from
the protocol has strictly positive speed (s'=(6+15u²−24u³+15u⁴)/8)
and identical endpoint angular derivatives. The Joukowski map is regular
and injective for |t|>=1: the only other preimage is m/t inside the hole.
The CCW/outward ordering has negative signed determinant; the area factor
uses its opposite everywhere. The field is polynomial Q2 in chart coordinates,
not rational isoparametric, and the dyadic extraction wraps angular indices.
The outer two coefficient rows retain their fixed mean. Curvature uses
local tangent length, **not** the prior 3D Cartesian mask. The blocked
hierarchy cannot gain at tips simply by increasing depth elsewhere.

Independent reference in `tests/references/inglis.py`: use exterior root
of z=c(t+m/t), phi=A t+B/t with A=c/4, B=−c(2+m)/4. On |t|=1 the reflected
potential psi=−A/t−B t−c(1/t+m t)phi'(z) gives the free wall condition.
Differentiate the complex potentials for stresses, not the numerical field.
Check far field, wall traction, both theoretical tip values and Cartesian
finite differences of the reference displacement. Outer L2 projection is
kept unchanged; wall errors include its effects. Locations sampled, not
certified bounds over continuous arcs.

| a/b | Last active level | Free | Exact tip | Computed tip | Tip error % | Wall L0 % | Wall final % | Blocked final % |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1|2|2176|3|3.001597|0.053|2.956|0.228|1.412|
|2|2|2176|5|5.006590|0.132|4.500|0.374|3.392|
|4|3|2512|9|9.007041|0.078|9.069|0.463|7.681|
|8 (reserved)|4|2848|17|17.001551|0.009|20.086|0.701|17.039|

The blocked last spaces have 1,912 free components, not equal budgets here.
A mask can be empty or contain no complete new supports. Idle steps repeat
scores, not evidence for extra refinement. Through-turn aspect 8 wall
errors L0..4: 20.086, 7.445, 2.415, 0.920, 0.701%. Final maximum sampled
hoop locations within 0.0015 b of a tip for noncircles. Across both studies:
maximum relative tip-order sensitivity 4.41e-7 or less, relative residual
below 2.21e-15, sampled seam component gap below 4.14e-14 in stress units.
The seam check compares angular basis traces at the wall with the common
chart Jacobian; independent one-sided geometry checks on the quarters.
No claim on arbitrary shapes, rates or numerical stability beyond these runs.

## Native side-opening layer, not a new whole-body partition

![Actual translated layers and archived FEM stations](periodic-turn-thb/collars.png)

Dark line: recorded spline. Green: layer and span cuts, viewed along Y.
Dots are projected archived peak positions (orange outside). Only the
straight entry material common to the respective parents is used. Caps,
chamfer, intersection and remaining material are not repartitioned here.

Both projected joins **fail** exact tangent alignment: direction changes
3.570 and 5.096 microradians (left/right) on the recorded nets. A regular
smooth chart continuing this wall as a single coordinate edge would need
parallel positive tangents. No smoothing or angular tolerance substituted.

Instead use coordinates (u,r,w) on each oriented polynomial arc,
F=(X(u)+d r, lo+(hi-lo)w, Z(u)). Exact tests on the input controls give
monotone X in each native slab, strict transverse Z on each selected arc,
matching endpoints, room up to the opposite cap and a common Y interval.
Moving in signed X toward the extremum at fixed Z stays on the material
side by wall monotonicity. Beyond the extremum the adjacent slab contains
the full height and width needed. The determinant d(hi-lo)Z' has positive
Bernstein coefficients on each closed span. Ordered disjoint Z interiors
and affine X,Y slices imply local injectivity and no duplicate interiors.
This proves inclusion of the layers, **not** a volume partition of the rest.

At each seam, prescribe trace f(r) and physical Z derivative g(r), both
multiplied by w²(1−w)². Cubic Hermite extension in u needs the *side-specific*
slope Z'g + X'f'/d. This cancels the shear in the inverse map. The trace
fixes the two other physical derivatives. Two compact scalar witnesses per
seam: (f,g)=((1−r)³,0) or (0,(1−r)²). Exact polynomial checks include zero
jets on all artificial termination faces. They have finite stiffness on
these regular charts. They are **not** a complete THB basis, and global
rank, quadrature and conditioning after insertion are untested.

| Check | Left | Right |
|---|---:|---:|
| Signed X width (mm) | −1.752505 | 2 |
| Extended Y interval (mm) | −21 to −5.574074 | −21 to 7.091859 |
| Spans, short → extended | 10 → 28 | 4 → 24 |
| Extended seams / scalar witnesses | 27 / 54 | 23 / 46 |
| Lower bound on absolute Z derivative (mm per span parameter) | 0.077970 | 4.3634e−7 |

The last small bound warns against assuming good scaling; it is not itself
a condition number. The short pair covers B0.5 only. Full monotone chains
include A0.5, A1 and B0.5, with radial coordinates 0.338, 0.938 and 0.359.
At these interior stations the derivative mode has nonzero X derivative.
B1 is **outside** by 0.15731 mm along X at the same Z, not normal distance.
No width adjustment. A1 is close to the zero-jet cutoff: mere inclusion
says little about approximation power. These are post-construction checks
against known stations, not blind evidence of accuracy. See
[short](periodic-turn-thb/native.json) and [extended](periodic-turn-thb/extended.json).

Next test support in an entire material-side distance band, not particular
stations. Examine the metric distortion and the remaining stock before any
full insertion. [Open issues](../blockers/2026-12-19-periodic-turn-thb.md).
