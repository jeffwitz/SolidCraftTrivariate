# From Boolean sketches to offset-guided adaptive splines

**Review dossier · original `341e2b8a` and native-domain follow-up · research, not a new solver default.**
[Status](STATUS.md) · [Paired study](results/offset-thb-dirichlet.md) · [Reproduction](../scripts/experiments/offset_thb/README.md)

**Question for an independent reviewer.** Given a solid described by intersecting
spline extrusions, should we spend additional degrees of freedom on local
wall-following modes, a finer immersed hierarchy, or a new fitted partition?
Which experiment would distinguish alignment with the wall from just adding
more functions? The answer matters both to stress prediction near notches
and to the eventual use of wall-following coordinates for deposited material.

**What we know.** Under uniform platen travel both final spaces pass the
predeclared checks on one homogeneous part. The offset correction improves
four von Mises line norms. It barely changes the total reaction, costs more,
and is not needed to pass. Two earlier comparisons at nearly equal numbers
of unknowns failed. No equal-time advantage, general convergence, complete
fitted U-spline construction or printable path follows from this result.

**Update: physical walls restored in a separate replay.** The original study
below used a sketch surrogate for integration. [The new matched trial](results/native-offset-thb.md)
uses native faces and the same guide charts. Section 8 distinguishes the two;
no historical measurement or gate has been overwritten.

## 1. Which construction was actually run?

There are three distinct objects: the **physical boundary** defining where
material exists, **guides** suggesting how to orient a coordinate system,
and the **trial space** in which we solve for displacement. A guide can be
thrown away. A Boolean boundary, a material interface or a prescribed bead
cannot silently move with it.

```text
Design history: stock + through cut + blind cut + entry bevel + outer round
  |-- material intervals -----------------------> bulk integration
  |-- lateral sketch turns --> two cubic charts -> local and cross work
  |-- curvature + boundary events --------------> transverse Q2 THB
  `-- blind depth + bare pilot residual --------> shared depth knots
                                                     |
                         same body, supports and load, two solves
                            |                         |
                      bulk THB only           bulk THB + both bands
                            |                         |
                            +----- raw field readout -+
                                          |
                      independent STEP FEM under the same travel
```

The certified distance front, the planar topology pilot, the fitted through
strip and the single sector terminating on the other cutter are **separate
experiments**, not four library calls in that pipeline. They explain the design
and where a future general builder could get its constraints. Sections 2–3
trace those experiments. Sections 4–8 describe the actual whole-part solve.

## 2. Why start at the walls?

A re-entrant turn can concentrate stress. Projecting each sketch extremum
through the material as a block boundary places a change of parametrization
where the gradient most needs resolution. C0 displacement is conforming for
ordinary elasticity but does not couple normal derivatives. A common face,
matching control points or a smooth-looking surface does not ensure the
same **physical** gradient on both sides. For a regular chart with Jacobian
`J`, the test is equality of `J^{-T} grad_param(u)` as well as equality of `u`.
A field smooth in physical space can have different parametric derivatives.

Conversely a smooth, overly restricted space can be too stiff. Continuity
is neither the sole cause of earlier failures nor a substitute for independent
approximation modes. This motivated two decisions: carry information around
a turn rather than cutting through its tip, and give the rest of the solid a
field that works even if no valid wall chart is available.

### Metric fronts versus disposable construction guides

For an opening bounded by `C(s)` let `n` point from the void into material.
The candidate `C(s) + d n(s)` aligns with the wall for small distances. At
a focal point the tangential derivative can vanish; non-neighbouring normals
can meet even sooner. Sampling a chain of positive Jacobians is not a proof
against either failure. A rational curve need not have a rational unit normal.

The [metric primitive](capabilities/concentric-fronts.md) takes a planar
rational loop in a supplied local frame, increasing positive distances and
optional competing boundaries. It checks radial ordering. The convex exact
arm uses rational offsets and circular joins when available. Otherwise it
requires a common convex polygon with rational unit normals, with the
source-to-chord and displaced-vertex errors each bounded by half `APPROX`.
It constructs lines and circular arcs of the polygon expanded by a disk.
Sharing one generator keeps fronts nested. A deep dent, insufficient clearance
or an incomplete bound is not permission to bridge the gap. This certificate
concerns exterior **distance levels** for the admitted class, not curvature,
inner erosion of arbitrary stock, a 3D surface offset or a bead trajectory.

![Distance fronts on a straight-entry section, not across the crossing](figures/offset-review/fronts.png)

For **guides** we instead use normals to position handles and spline rows.
If the guide is not a product surface, constant distance is unnecessary.
What matters downstream is the final wall, coverage, orientation, support,
conditioning and integration. This is precisely where a fitted analysis
prototype and a manufacturing operation have different obligations.

### When may inner and outer fronts morph?

The [planar pilot](capabilities/boundary-morph.md) implements a conservative
answer, rather than assuming that a single middle contour exists:

1. Orient every loop with material on the left. Seed displaced polygonal
   collars on all walls. Reject self-conflicts, inverted corners, misplaced
   anchors or loss of chords or area in the pilot triangulation.
2. At mesh vertices measure distance to each anchor loop. Within triangles
   intersect the linear fields `d_i = d_j`, retaining only ties closer than
   every other wall. Group simultaneous contacts. This is an inter-wall
   medial guide, not the full medial axis or a 3D medial surface.
3. Independently solve a discrete harmonic progress coordinate, zero on
   inner anchors and one on the outer anchor, using positive mean-value
   weights. Sweep sublevels and record the sets of hole identities merging
   at each event. This potential is not a physical distance.
4. Match **ancestry**, not centroids, number of loops or numerical levels.
   Reserve intervals around mergers. If contacts predict `(2,3)` first but
   the potential gives `(1,2)`, withhold the intermediate branch. Unrelated
   regular branches can continue. Ambiguous ties are not nudged away.
5. On each agreed regular branch transport a seam along an increasing path
   and correspond levels by normalized perimeter. In the common-polar
   annulus case, invert the original rational rims and clamp the radial
   spline to them. Never use pilot polygons as the final design walls.

![Branch ancestry can disagree even with the same number of loops](figures/offset-review/compatibility.png)

Matching ancestry is necessary in this pilot, not sufficient for a bijection.
There is no chart through a merger. A generic solution needs a transition
construction **or** a background field that covers the reserved material.

## 3. Two ways to lift the idea into volumes

**Retrofit an existing partition.** The [through-strip prototype](capabilities/volume-morph-iga.md)
walks oriented, regular, parallel fibre bundles between distinct wall labels.
An offset tangent plane at requested pitch `p` suggests a distance
`p / |n·e|` along a unit fibre `e`. Reject grazing incidence; use the smaller
shared request, capped at one quarter of fibre length. A cap would be wrong
for a prescribed wall thickness; here it only spaces internal controls.
Opposite ends drive a monotone Hermite transition with harmonic-mean slopes.
Two double knots at thirds give three cubic spans with C1 internal joins.
The same eight axial functions carry position and displacement. Replace rather
than stack interior controls. Shared columns change only by agreement of all
incident uses; otherwise prolong the old column. Check homogeneous gauges,
weights and traces. This preserves much of the old mesh, including its
incompatible contacts. Refining inside a cell does not fix those contacts.

![Two-sided fitted strip construction on existing volumes](figures/offset-review/layers.png)

**Rebuild from the sketches.** In the [local sector](capabilities/sketch-offset-space.md)
there are no incoming cells or inherited internal faces. Work in a local
frame `(X, Y inward from the entrance, Z up)`. Find the reversal by solving
for zeros of the sketch derivative and select the near branch of the other
cut. Keep clearance before the next arc or branch event. The prototype
requires a monotone predecessor, compatible normals, one local reversal and
an unambiguous pair of bore hits. It cannot simply pick the first of several
unclassified branches.

* Match the lateral curve `C` to a temporary two-half elliptical transition
  `B` along polar directions. The cubic radial controls are `C`, `C+h n_C`,
  `B−h n_B`, `B`, with handles limited to a third of local separation.
  The outer row is an artificial port, not the stock boundary.
* Invert the near bore branch at the new abscissae and interpolate the
  termination depth in the same section space. Run linearly through the
  entrance bevel, with compact radial setback, then add a C1 quadratic
  correction to reach the other tool. This is a numerical fit.
* Use a speed-weighted relation between opposite angular rows except on
  the independent wall row. Only taper-affected rows release the bevel-end
  depth knot to C0. Prolong the remaining C1 rows; simple interior cubic
  knots are C2. Check extraction, wall residuals, orientation and inverse
  evaluations. The artificial transition is clamped in a **local** load
  test. The bevel jump remains; do not score this as a service-load result.

![The single reconstructed sector reaches the other cut; the final correction does not](figures/offset-review/sector.png)

Neither construction supplies a complete fitted atlas. The next step was
to keep the useful wall-aligned section but stop the independent correction
**before** the risky termination. That trades fitted coverage for the ability
to solve the entire body without an artificial internal boundary condition.

## 4. Recreate the full material domain, not the old cell layout

The [input archive](results/opening-bevel-fit/inputs.zip) and [hashes](results/opening-bevel-fit/inputs.sha256)
contain the design and job. [Input and interval code](../scripts/experiments/sketch_offset_crossing/material_intervals.py)
checks the archive, reads `section` and `edits` through the [history adapter](../scripts/experiments/sketch_offset_space/history.py)
and uses the benchmark frame. The old fitted control net and FEM stresses are
not inputs to the new partition. The adapter is restricted: rectangular
stock, upright through removal in XY, orthogonal blind cut in XZ, compatible
round and bevel. The whole-part replay explicitly checks its axis frame.
This is not a general SolidCraft feature interpreter.

At each X station compute ordered intersections of the original cubics and
classify the remaining intervals. In the central shared depth slab the bore
excludes a set of Y intervals independent of Z; the lateral removal excludes
Z intervals independent of Y. Consequently the remaining section is
`(Y slab minus bore) × (Z stock minus lateral opening)`. Integrate this
product of **material** intervals, not a sum of two negative cutter volumes.
This counts the common void exactly once. It relies on the bore being away
from the lip and before the blind floor; do not extend the product identity
to arbitrary oblique operations.

* At the entrance interpolate the normal setback using 513 samples per
  cubic and shared end normals. Taper it to zero over the 0.25 mm bevel.
* At the 40 mm blind depth restore the back material. In the R2 cap inset
  the sides by `R(1−cos θ)` at `Z=H−R+R sin θ`, keeping the through opening.
  Only the remaining **flat** top receives the platen constraint.
* Split integration at sketch extrema, slab limits and carrier knots. Use
  composite station quadrature with cosine substitution at X breaks and
  spline product primitives on line intervals. The [pressure-domain audit](results/sketch-offset-crossing.md)
  found q9 volume 166926.145 versus STEP FEM 166926.294 mm³ and top area
  3066.947 versus 3066.957 mm². Agreement of integrals does not prove a
  boundary tolerance, injectivity, or exact agreement between geometries.

**Three separate statuses.** Full-domain numerical coverage is checked by
interval bookkeeping and integral comparisons, not a new CAD audit. Chart
orientation is sampled, not certified on every closed span. Analysis is
assessed for the specific field, load and integration orders below, not for
arbitrary singular maps. The construction does not update STEP or the host.

## 5. Build and couple the actual trial functions

The baseline is an open quadratic Cartesian spline grid, initially about
3 mm pitch with extra X and Z subdivisions near turns. Restrict its functions
to material; they need not align to a hole. Simple internal knots give C1.
A single set of bulk coefficients crosses the old atlas faces. This avoids
introducing a transmission condition at a face that has no physical meaning.

The [two bands](../scripts/experiments/sketch_offset_crossing/bands.py)
use the cubic section from Section 3, not its variable-depth termination.
One turn is constructed in a reversed section frame. Check for additional
branches and interference with the bore. Use 32 angular intervals with
additional multiplicity at the join and eight radial intervals. Keep only
four of eleven radial rows; active support ends at radial parameter 0.5,
**not** a fixed distance in mm. Exclude angular end and central join modes
and the first and last two axial functions so value and first derivatives
vanish where the correction dies out. No such extinction is required at the
actual free wall. These choices protect continuity but remove approximation
power near the exits.

| Measured band | Y from entrance (mm) | Scalar modes | Why stop? |
|---|---:|---:|---|
| Left | 0.25 to 18.4345703125 | 720 | Stop at conservative bore hull |
| Right | 0.25 to 40 | 1560 | Clear of bore, stop at blind floor |

These are outcomes on this part, not rules for identifying a part. The
actual cutter intersection, lip and round have **bulk coverage only**.
The local charts are neither a second material nor a replacement for the
background. There is one vector displacement:

```text
u = T d + M_left a + M_right b
strain(u) = sym(grad u)                 stress(u) = C : strain(u)
K_ij = integral over material of strain(phi_i) : C : strain(phi_j)

       [ K_TT  K_TL  K_TR ]
K    = [ K_LT  K_LL    0  ]      (disjoint correction supports here)
       [ K_RT    0   K_RR ]
```

Each scalar mode has three components, hence 6840 extra unknowns. Transform
local gradients into physical coordinates before forming strains. Assemble
the bulk once on the solid, self and cross terms on band supports. Dropping
cross work would solve a different problem. Overlapping future bands would
need their mutual blocks and an independence check. There are no Nitsche
springs at band exits. In the homogeneous case the common bulk cancels from
a two-sided difference; a zero value and gradient extension leaves no stress
jump there. It says nothing about accuracy of the stress common to both sides.

For the [coupling quadrature](../scripts/experiments/offset_thb/couple.py)
subdivide each angular/radial span 3 by 3, use `2q` points per direction per
subspan and split Y at knots for the depth products. This oversamples curved
crossings of background knot planes rather than clipping them exactly.
Check q6 against q9, affine work, rigid spin, physical gradients and an
independent boundary integral. Small cut supports and near-dependent columns
remain conditioning issues even with smooth traces.

## 6. Refine what the current field cannot resolve

### Transverse hierarchy: use geometry before seeing stresses

[Original freeze `0d5bba02`](results/offset-thb-dirichlet-protocol.md) ·
[Extraction](../scripts/experiments/offset_thb/ladder.py) · [Moments](../scripts/experiments/offset_thb/forms.py)

1. Grade the first and last Z spans at the midpoint and twice halve the
   entrance-side Y span. Level zero is archived and lacks this grading;
   zero to one is **not** an isolated THB effect.
2. Evaluate absolute curvature `|X'Z''−Z'X''| / (X'²+Z'²)^(3/2)` at 4097
   stations per lateral cubic. Retain the strongest station per arc if at
   least half the overall maximum. This is a geometric heuristic: a low
   curvature load introduction or a sharp corner can be missed.
3. For each of three levels mark the nearest six X and five Z parent spans
   by normalized centre distance, clipped to the preceding window. Halve
   both directions. Use **whole support containment**, not a basis centre,
   to choose fine functions. These counts are frozen experiment settings,
   not universal meshing rules.
4. Expand old Q2 functions by knot insertion, delete contributions from
   fine functions wholly supported in the window, remove emptied parents
   and activate those children as unit columns. Tensor the XZ hierarchy in
   Y. This truncation limits overlap while retaining the coarse field.
5. The finest nonuniform carrier is not the active basis. For extraction
   `E` with `u_fine = E u_active`, pull back `K` by `Eᵀ K E` and the cross
   blocks by `Eᵀ`. Check positive extraction, partition of unity, affine
   precision and nested values/gradients **before** the weak-support screen.
   These properties need not survive arbitrary row deletion. Keep the two
   fitted spaces unchanged so a paired comparison isolates their addition.

### Depth: use equilibrium in directions that are absent

The reaction barely changed from transverse level 2 to 3 (0.011 N hybrid).
This prompted a **separate** [freeze `3e5648eb`](results/offset-thb-depth-protocol.md),
not a change to the original success rule. [Marking code](../scripts/experiments/offset_thb/depth.py).

Start with the unaugmented level-2 q6 solution, including prescribed values.
The equilibrium residual on its own free test space is almost zero. Instead
try each Y span midpoint and the blind floor if new, on a common Q2 overlay.
For each candidate choose an independent single-insertion function with
Greville point nearest the knot. Tensor with transverse functions and each
free Cartesian component. Exclude constrained traces and weak rows. Score
one knot by summing over these test directions `w`:

```text
r(w) = external_work(w) − elastic_work(u_h, w)
score(knot) = sum_w r(w)^2 / elastic_work(w, w)
```

This is the diagonal estimate of work released by extra modes. It ignores
correlations, depends on the basis, and is neither an upper error bound nor
a goal-oriented stress estimator. The largest of 19 candidates was the blind
floor. Insert the top six at 22.5, 34.5, 37.5, 40, 40.5 and 43.5 mm. Use the
**same** marking for both arms, reassemble and solve at both orders. These
knots run through the section: XZ is local THB, Y is adaptive tensor grading,
not fully localized 3D THB. The probes and FEM fields are read only later.

## 7. Physical boundary conditions and materials

### Three different top controls

Bottom fully fixed, top tangents free, remaining surfaces traction-free.
The homogeneous study uses `E = 70000 MPa`, `ν = 0.33`. Integrate a traction
against every active trace of the **total** field. For prescribed motion,
first ask whether that trace can represent the chosen datum. Here the bands
vanish on the top and base, not on all possible load faces.

| Control | Equation or implementation | Matching oracle |
|---|---|---|
| Pressure | Downward 1 MPa on the horizontal flat only | STEP FEM P5 under pressure |
| M: one mean | `gᵀu=d`, where `g` is the area-normalized vertical trace integral; multiplier `R=d/(gᵀK⁻¹g)` | Linear pressure response scaled to the specified mean |
| U: uniform travel | `u_z=d` on the entire physical flat; eliminate only prescribed components after lifting | Separate NGSolve FEM with the same uniform travel, `Uref` |

The pressure FEM mean `d = −0.001235415760227482 mm` sets the U datum.
Pressure and U are **not** equivalent: the pressure solution varies over the
face and the U reaction is 46.41% larger on the FEM. U is bilateral, not
unilateral contact. [Matched experiments](results/dirichlet-crossing.md).

![A fixed average is not uniform displacement](results/dirichlet-crossing/top.png)

For U, [select traces geometrically](../scripts/experiments/offset_thb/solve.py).
A top parametric support may be entirely above the round or inside the bore.
Intersect supports with the inset flat, split at bore and knot events, then
verify nonzero area. Inferring overlap from the sign of a difference of
primitives falsely constrained 70 rows; that run was discarded. See the
[regression](../tests/regressions/offset_thb_platen.json). For depth grading
838 vertical traces remain, including three tiny positive traces that would
fail the free diagonal screen. Prescribe them anyway (`771e4775`); do not
restore screened free rows. Solve the lifted free system
`K_ff u_f = f_f − K_fc d` with the frozen relative diagonal screen `1e−11`,
symmetric scaling and a direct SPD solver. Recover reactions from the full
residual, check base balance independently and reconstruct the surface field.

A fitted interpolatory edge can simplify lifting, but spline coefficients
are not generally nodal values. A curved immersed trace need not admit such
elimination. The [annulus test](results/dirichlet-crossing.md) uses symmetric
Nitsche on the total radial trace: consistency and transpose terms plus a
penalty estimated by a discrete traction/strain eigenproblem. Evaluate both
fields in all boundary terms. That test is not a general 3D cut stability
proof. Do not copy the flat-top mask to arbitrary curved selections.

### Homogeneous material is not a bonded skin

For a spatially varying elastic law evaluate `C(X)` in the strain integral.
For a sharp bond split quadrature by physical phase, enforce displacement
continuity and balance **traction**, not the entire stress tensor. A jump
in stiffness generally requires a jump in normal strain. A global C1 field
with only a material lookup can suppress it. The radial cylinder control
releases a cubic knot to C0 at the bond, while keeping smooth extinction away
from it. This passes two cylinder contrasts, not the general crossing.

In the [separate skin trial](results/bonded-skin-crossing.md) two nominal
0.75 mm tool sleeves are united and clipped to material; the shared interface
also drives conforming FEM. It is not a 3D distance shell. At 2000/500 MPa
and `ν=0.30` the q9 hybrid misses reaction by 1.698%, skin lines by
5.797/5.406% and core lines by 8.746/9.229%. The FEM mesh change itself
moves skin lines by about 4%. **Failed**, not repaired by the homogeneous
THB follow-up. FFF would also need a deposition model, orientation-dependent
properties, calibration and independent validation.

## 8. Read the comparisons without mixing problems

A and B are different probe depths; 0.5 and 1 mm are wall offsets. Each
line has 2224 common physical stations. Use raw stresses and the relative
Euclidean norm of the **vector of station von Mises values**, not a relative
error at the worst point, nor a tensor norm. Peaks are separate sampled
metrics. The FEM is a discrete comparator, not an exact solution. None of
these lines directly certifies the lip or a continuous singular maximum.

### Same U condition, homogeneous body, q9

[All orders and timings](results/offset-thb-dirichlet.md) ·
[Machine-readable results](results/offset-thb-dirichlet/metrics.json) ·
[Raw tensors](results/offset-thb-dirichlet/stresses.npz)

| Space | Free components | Reaction error % | A 0.5 % | B 0.5 % | A 1 % | B 1 % |
|---|---:|---:|---:|---:|---:|---:|
| FEM U | 989443 | reference | — | — | — | — |
| Bulk 0 | 39855 | 1.4214 | 6.8625 | 6.8031 | 4.7716 | 5.1427 |
| Hybrid 0 | 46695 | 1.2973 | 2.8263 | 2.8348 | 1.9757 | 1.9504 |
| Bulk 1 | 56079 | 1.1061 | 2.5630 | 2.7137 | 1.5957 | 1.5788 |
| Hybrid 1 | 62919 | 1.0868 | 1.0122 | 0.9784 | 1.0227 | 0.9303 |
| Bulk 2 | 62799 | 1.0910 | 1.2834 | 1.2051 | 1.1887 | 1.2311 |
| Hybrid 2 | 69639 | 1.0839 | 0.8861 | 0.7865 | 0.9257 | 0.8704 |
| Bulk 3 | 69066 | 1.0904 | 1.2313 | 1.1467 | 1.1872 | 1.2254 |
| Hybrid 3 | 75906 | 1.0837 | 0.8582 | 0.7617 | 0.9211 | 0.8587 |
| Bulk 2 + depth | 81467 | 0.9705 | 1.2731 | 1.2151 | 1.1696 | 1.2141 |
| Hybrid 2 + depth | 88307 | 0.9689 | 0.8637 | 0.7834 | 0.9085 | 0.8617 |

![Circles are the transverse series; diamonds restart at level 2](results/offset-thb-dirichlet/ladder.png)

* **Original verdict: fail.** Neither hybrid 1 vs bulk 2 nor hybrid 2 vs
  bulk 3 passes the 1% reaction gate despite nearly equal free counts and
  lower line errors. A local improvement is not a budget win.
* **Depth verdict: both pass** at q6 and q9. Reference reaction 4490.426 N,
  bulk 4534.004 N, hybrid 4533.933 N. Under uniform travel `2U=|R d|`;
  the energy scalar and reaction errors are the **same test**, not two
  independent confirmations or the energy norm of the field error.
* At the same depth grading, 8.40% more unknowns reduce the two primary
  norms by 32.2% and 35.5%. Full-tensor hybrid errors remain 1.51–1.67%.
  Bulk hits both FEM primary peak stations; hybrid misses by 0.05045 mm.
  Neither the one-mm peak amplitudes nor all comparisons favour the hybrid.
* The gates include 5% on all line norms and peak amplitudes, correct end
  within 0.75 mm on both half-mm lines, balance and work checks, q6/q9
  stability and sampled band jumps. Across 75636 two-sided samples per
  hybrid solve the tensor gap is below `1.2e−13 MPa`. No global proof.
* The q9 direct solves took 25.41 s bulk vs 45.09 s hybrid, excluding
  assembly. Shared bulk assembly about 42 s, additional coupling about
  42 s, marking about 27 s after the pilot. Single observations with
  concurrent jobs. More connectivity and denser factors can dominate cost.
  Do not convert a free-component ratio into a speedup.

![Unsmoothed stresses at the two turns under identical platen travel](results/offset-thb-dirichlet/profiles.png)

### Follow-up: same THB space, native walls, no interpolated bevel

[Protocol](results/native-offset-thb-protocol.md) · [Full results](results/native-offset-thb.md)
· [Replay](../scripts/experiments/native_offset_thb/README.md).
The **design** was never replaced. What had changed was the integration
domain. Recover 66 through and 72 lateral cubic pieces, the two actual rows
of the ruled bevel and the rational round meridian from the audited native
parents. Verify them against the wall projections, the top face and floor.
Keep the same guide functions. At each angular station intersect the radial
fibre with the native wall and move the integration endpoint, not the wall.
Where necessary extend the first polynomial piece slightly. Apply the same
limit to the band and its coupling to the bulk. No material is assigned
by an offset guide alone.

Three distinct checks answer three distinct questions:

1. **Domain:** all 626 oriented regions, including partial faces, give
   166926.194296 mm³ by divergence. For ten total-degree ≤2 moments, the
   largest difference from the q9 intervals is below 3.2e−11 of the volume.
   This is independent global verification, not grid-cell integration by flux.
2. **Trial maps:** exact signed derivative bounds on all 256 extended cubic
   section patches and simple-rim checks on both charts. The certificate
   concerns the binary control nets interpreted as rationals. The native
   fibre intersection itself is still checked numerically, not certified
   continuously. Separate CAD bounds do not imply a cumulative micron claim.
3. **Mechanics:** both arms pass at q6 and q9 with the same FEM U oracle.
   The q9 results are below. The correction changes the hybrid reaction
   by only 0.0094 N; it improves provenance, not demonstrated accuracy.

| Native replay | Free | Reaction error % | A 0.5 % | B 0.5 % | A 1 % | B 1 % |
|---|---:|---:|---:|---:|---:|---:|
| Immersed | 81467 | 0.9707 | 1.2730 | 1.2151 | 1.1696 | 1.2142 |
| Hybrid | 88307 | 0.9691 | 0.8636 | 0.7835 | 0.9085 | 0.8618 |

The first probe line starts 5.5295 mm behind the entry. New local FEM probes
are required before drawing conclusions about the chamfer itself.

### Earlier work: same bevelled design, pressure instead of U

These runs use the pressure reference (999087 free components, 1.894484 N mm).
They do **not** rank against the U table. Geometric representations, spaces,
quadratures and costs differ. Errors below are absolute relative percentages.

| Method and source | Free | Half-work % | A / B at 0.5 mm % | What changed the decision |
|---|---:|---:|---:|---|
| [Fitted rational q8](results/opening-bevel-fit.md) | 33465 | 10.000 | 39.385 / 40.690 | Valid geometry did not control physical stress jumps |
| [Physical first jets q14](results/full-jet-crossing.md) | 26112 | 19.832 | 45.875 / 34.329 | Smooth traces but too restrictive on this atlas |
| [Fitted wall THB](results/fitted-wall-thb.md) | 70968 | 19.706 | Both fail | Compact lifts do not span all marked material |
| [Material-site MLS q6](results/material-sites.md) | 47919 | 0.447 | 2.375 / 2.107 | Smooth physical approximation; A peak error 5.127% fails |
| [Sketch bulk q9](results/sketch-offset-crossing.md) | 40485 | 0.723 | 5.339 / 5.549 | Whole-body field, underresolved turns |
| [Sketch hybrid q9](results/sketch-offset-crossing.md) | 47325 | 0.422 | 2.424 / 2.475 | Better norms; wrong B end |
| [Archived immersed THB q8](results/opening-bevel-fit.md) | 65970 | 0.607 | 0.474 / 0.584 | Pass; strong control, not the paired U grid |

Related routes and why they were not silently folded into the final method:

* [Wall junctions](capabilities/wall-junctions.md), [rail layers](capabilities/rail-layers.md)
  and [prism fans](capabilities/triangular-edge.md) address construction and
  topology. [Mixed charts](capabilities/mixed-c1-chart.md) and [chains](capabilities/mixed-c1-chain.md)
  demonstrate physical C1 on admitted joins, not arbitrary hex/prism/tet stars.
  [Retiling and interior corrections](results/retiled-hybrid.md) did not
  deliver a passing alternative. [Periodic turn trials](results/periodic-turn-thb.md)
  distinguish a good local chart from coverage of a native crossing.
* On an **earlier rounded configuration**, [Nitsche](results/nitsche-crossed-fem.md)
  weakly couples independent displacement traces with traction consistency,
  its transpose and a scaled jump penalty. [Common trace quadrature](results/overlay-crossed-fem.md)
  integrates the same physical face fragments on both sides. Better integration
  does not add missing trial directions or ensure pointwise stress continuity.
  Do not mix that earlier geometry with the bevelled reference.

## 9. What might transfer, and what would falsify it?

**Proposed design, not implemented or qualified.** Treat a model as oriented
material regions with persistent wall ancestry and an operation tree. Keep
geometry classification, guide generation, trial-space choice and verification
independent. Default to the simplest qualified field for the actual load.

| Obstruction | Generalization to investigate | Refusal or discriminating test |
|---|---|---|
| Many intersections, islands, tangencies | Split fibres at all ordered events, evaluate the Boolean tree on each interval, propagate branch identities across slabs | Reject unclassified order, lost components and uncertain coverage; compare independent boundary and volume oracles |
| Competing fronts or a narrow ligament | Construct both sides only within verified regular branches; reserve junctions for a transition or the common bulk | Vary clearance, orientation and scale; refuse folds, overlap or a forced morph through changing ancestry |
| A curved 3D wall | Transport local frames, bound focal and self-contact distances, match adjacent charts in physical coordinates | Check the complete map and trace orientation; planar distance certificates do not transfer |
| Blind floors or new loads | Use independent local X/Y/Z THB details and wall modes, rank projected residual gain per measured cost | Re-solve and re-mark; test redundancy, small cuts and sensitivity to quadrature, not just free count |
| A bonded interface | Preserve displacement and allow the necessary strain jump with fitted phase modes or stable coupling | Compare phase-wise stresses and opposite tractions against a converged matched FEM |
| FFF toolpaths | Replace disposable guides by manufacturing constraints on spacing, reach, overlap and orientation | Separate process tolerance, calibrated material response and path validity; never export the guide as a certified bead |

For the next claim freeze comparable wall time **including** selection,
assembly, factorization and memory; same hardware, threads, repeated runs,
matched geometry and loads. Compare bare adaptive THB, the same bulk plus
bands, and extra Cartesian details at the same cost. Include a rotated and
rescaled case, a different topology with more than two intersections, a
second loading, and held-out wall, floor, lip and intersection probes.
Refine the independent FEM and quantify uncertainty before interpreting a
small difference. Reject a general advantage if it disappears at equal
cost or fails to transfer. Do not use the oracle to place trial functions.

## 10. Independent review and reproduction

1. Read the [original protocol](results/offset-thb-dirichlet-protocol.md),
   [depth protocol](results/offset-thb-depth-protocol.md) and [platen reference](results/dirichlet-crossing.md)
   before the scores. Freeze history: `0d5bba02`, `3e5648eb`, `771e4775`;
   scored archive `341e2b8a`. Four lines were withheld from solving, but
   the geometry and earlier trials were known. This is not a blind corpus.
2. For a short audit use the environment and exports in the [replay README](../scripts/experiments/offset_thb/README.md).
   From the repository root, after those exports and **before** changing to
   the temporary solve directory, run:

   ```bash
   (cd docs/results/offset-thb-dirichlet && python3 "$H/test_ladder.py" -v)
   ```

   The five tests include nested jets, depth details, trace regressions and
   independent principal-stress readback of 64 line scores. This checks the
   archive, not a fresh FEM solve. [U reference data](results/dirichlet-crossing/stresses.npz)
   and [FEM rebuild instructions](../scripts/experiments/dirichlet_crossing/README.md)
   are separate. Do not substitute pressure tensors.
3. For the full replay follow the linked README in an empty working directory:
   `forms → couple → solve → assess → depth → extended → assess → summary`.
   Compare 12 transverse and 4 depth solves with the stored metrics, then
   regenerate both figures. Level zero comes from the earlier U archive.
4. Review questions: Does zero-jet extinction hide errors just beyond the
   measured lines? Can a projected block residual distinguish genuinely new
   wall modes from near-duplicates? How should a general builder handle
   branches where normals meet before the requested offset? What independent
   quantity, beyond the common reaction/energy scalar, should gate transfer?
