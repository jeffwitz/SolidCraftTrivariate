# Cubic axial enrichment at near-quadratic whole-solid dimension

**Claim · C5, no hierarchy** · [Joint freeze](cubic-axial-protocol.md) `14f14ba6` ·
[graded FEM](floor-oracle.md) · [original study](axial-floor-fem.md) ·
[fields](cubic-axial/) · [unrounded results](cubic-axial/scores.json)

**Raising the axial degree recovers the missed central pressure check.** On
624 new central layer probes, the tensor difference to the finer graded FEM
falls from 6.56 to 3.25% under pressure and from 4.52 to 2.25% under
prescribed travel, comparing quadratic C⁰ to cubic C¹. Both layouts give the
same rounded numbers. Cubic C⁰ gives 3.01 and 2.05%, respectively. The gain
is not evidence that imposing C¹ by itself improves stress accuracy.

**No superiority claim.** The outer lip band and wall ends still fail under
both loads, the wall band remains ungradable, the opening profiles still
fail, and some jumps increase outside the three joins. The cubic pair
cannot be distinguished reliably by these FEM fields. The new spaces
are offline controls, not a new default. No change to the original FEM
verdicts, immersed controls, kernel, THB or paper.

![Axial degree and continuity compared against both graded FEM fields](cubic-axial/layers.png)

## Experiment

* Same complete C5 solid, base clamp, homogeneous linear elasticity
  (70,000 MPa, ν=.33). P: top −1 MPa, measure strain energy. U: no pressure,
  top z travel −0.001235415760227482 mm with free slip, measure absolute
  vertical reaction. No changes to the CAD, faces or quadrature by space.
* H: 6,574 hexes. A: 6,542 hexes and 16 curved prisms in the two
  [turns](blind-floor-prisms.md). Only the three joins between four
  exact extrusion layers (3, 3, 1.75, .25 mm) in the backing are selected:
  192 quads on H, 168 quads and 12 triangles on A. All other faces
  require C⁰ only. No selection from the solved jumps or stresses.
* Whole-solid Galerkin solves at Gauss orders 6 (primary) and 4, Duffy
  coordinates on wedges. 16 new systems (two layouts × two cubics ×
  two loads × two orders), plus 24 archived quadratic systems reread at
  **all** sites. No stress recovery. The [graded reference](floor-oracle.md)
  uses four separate NGSolve solves, P/U on quadratic tetrahedral meshes
  N0/N1. No NGSolve result is used to tune a face, function or stencil.
* The new disjoint 1,632 sites are primary. A and the turns were held
  out of design and debug. The 1,632 exposed points are regression only.
  The full N and historical L comparisons are separate. A common shift
  in two FEM solutions is possible; opposite differences are not error
  bars. The FEM geometry is independent and not identical to the exact
  fitted maps. No conclusions at zero distance from the crease.

## Which spaces are being compared?

| Suffix | Axial polynomial | Join | Scalar slots per line | Affine correction |
|---|---|---|---:|---|
| 0 | quadratic | C⁰ | 9 | original |
| b | quadratic | C⁰ | 9 | matched |
| 1 | quadratic | C¹ | 6 | matched |
| c | cubic | C⁰ | 13 | matched |
| s | cubic | C¹ | 10 | matched |

The polynomial degree refers to the **base** field, not to the total
corrected physical field. Use the same [vertex-fit correction as b](axial-floor-fem.md#isolating-the-change-of-trial-space)
for b, 1, c and s, including the transverse extensions of the smooth
endpoint weights. It is evaluated from the actual nodal values, not from
interior Bernstein ordinates. Each stack has the same transverse Q2 (or
triangular P2) section throughout. Only the axial degree changes.

On one oriented line let `(a,b,c,d)` now denote the four cubic Bernstein
ordinates of one interval of length `h`. In the smooth version retain the
two outermost stack values and the two interior controls of each interval.
The join with the next interval of length `k` and first interior ordinate
`b_next` is

```text
d = (k*c + h*b_next)/(h+k) = a_next,
3(d-c)/h = 3(b_next-d)/k.
```

This is an equality in physical length, not parametric length. It holds
for every transverse coefficient, including on the perimeter. The
geometric residual is constant along each sweep line; the matched
vertex-fit interpolation `3t²−2t³` has zero axial derivative at both ends.
C⁰ already supplies equal tangential derivatives. Hence the full corrected
physical gradient agrees on each selected face of the product sweep.
This argument does not apply to arbitrary curved cuts.

The [implementation](../../scripts/experiments/recipe_trace/cubic.py) evaluates
the original matched field at true values `a,(a+3b+3c+d)/8,d`, then adds
exactly the cubic remainder

```text
N_transverse * 4t(1−t)(t−1/2) * (a−3b+3c−d)/4.
```

It vanishes at all old Q2 nodes, so it leaves the correction's input
unchanged. Extend it only on each incident axial entity, respecting its
orientation. On a side face only its incident transverse shapes survive,
with the same oriented remainder on both cells; it vanishes on the end
faces. No independent cubic trace on just one side of the mantle. Exactly
136 outside cells carry these extensions; 340 neighbors are checked with
stencil effects. There is no global cubic upgrade of the rest of the part.

The traces and the midpoint-null remainder recover all four ordinates:
if the assembled field vanishes, all old nodal values vanish, so the
linear fit and its correction vanish; evaluating the remaining polynomial
on the transverse nodal lines forces every remainder coefficient to zero.
Thus no extra kernel is introduced. Elevating the quadratic polynomial
on each span gives zero remainder with the same nodal correction; the
physical join relation is preserved by elevation. Hence **b ⊂ c and
1 ⊂ s ⊂ c**. There is no asserted inclusion of b in s, or of 0 in b.
The 1→s comparison adds four scalar coefficients per line. Going from c
to s removes three; going from 0 to s adds one, not zero.

On the actual corrected maps the largest column discrepancy in values
and physical gradients for these transfers is 2.0e−15 (order-3 diagnostic
on all 596/580 affected cells). The [seeded tests](../../scripts/experiments/recipe_trace/test_cubic.py)
check 50 generated hex/prism stacks, full column rank, volume, affine
energy, the values and gradients of a prescribed physical y³ on these
manufactured maps and projected stiffness actions. Refusals include a
zero length, missing endpoints and a misaligned line. This does not claim
global physical polynomial completeness or hierarchical nesting.

## Independent local comparison

Use the Frobenius norm of the raw tensor differences pooled over all
points in each group divided by the same norm of the reference. The same
rule applies separately to von Mises and displacement. A spread N0/N1
above 5% leaves the group unresolved. Otherwise both tensor and VM must
be ≤10% and neither may worsen by more than two percentage points vs 0
of the same layout. Scores, not rounded cells, decide. Lip in/out means
behind the floor inside/outside its footprint; wall means beside the
pocket in front of the floor. The [station definition](floor-oracle-protocol.md#locations)
uses different positive depths and offsets on each panel.

![New sites, whole group and load table](cubic-axial/fresh.png)

Each panel has 14 gradable group/load combinations per layout, 28 across
H and A. They are paired evaluations on the same solid, **not independent
replications**. For s vs 0 the difference is smaller in all 28 against
**both** N0 and N1 on each panel. In just 12 it is smaller by more than
the pair spread: central layers, end layers and inner lip ends for both
layouts and loads. Both comparators give the same conclusion for s vs b.

| Comparator for s | New: lower on both / by more than spread on both | Original: lower on both / by more than spread on both |
|---|---:|---:|
| 0 | 28 / 12 | 28 / 12 |
| b | 28 / 12 | 28 / 12 |
| 1 | 28 / 16 | 28 / 12 |
| c | 0 / 0 | 0 / 0 |

The stored `stable` flag tests sign agreement; `clear` additionally checks
magnitude vs spread at the primary N1. The table conservatively checks the
magnitude at **both** levels and excludes unresolved rows. This changes
only the original s vs 1 count (14 at N1, 12 at both). Cubic c has a
smaller difference than s on both levels in 27/28 new and 28/28 old
comparisons, with **no** separation above the spread. Hs vs As differences
are also below spread (at most 0.34 points). Neither continuity alone nor
the mixed topology is established as more accurate. Degree adds useful
freedom; C¹ can retain much of its benefit while suppressing selected jumps.

### What happens to the previous pressure failure?

Central layer tensor difference (%) to N1. The matched b control agrees
with 0 to the precision shown. H and A differ by <.01 point here.

| H panel / load | N0/N1 spread | 0 | b | 1 | c | s |
|---|---:|---:|---:|---:|---:|---:|
| New P | 1.15 | 6.56 | 6.56 | 6.67 | 3.01 | 3.25 |
| New U | .74 | 4.52 | 4.52 | 4.56 | 2.05 | 2.25 |
| Old P | 1.17 | 5.27 | 5.27 | **7.45** | 2.62 | 3.43 |
| Old U | .72 | 3.68 | 3.68 | 5.12 | 1.84 | 2.43 |

The exposed P deterioration of 1 is still >2 points against N1 and L5;
it is not repeated on the new P panel. Cubic s passes this central group
on **both panels, both layouts, both FEM pairs**. This repairs this one
comparison, not the entire floor.

| H, new central layers | VM difference (%) | Displacement difference (%) | Sampled peak / N1 (MPa) | Peak station distance (mm) |
|---|---:|---:|---:|---:|
| 0 P | 2.423 | .218 | 1.8066 / 1.8362 | .978 |
| s P | 1.078 | .206 | 1.8573 / 1.8362 | .978 |
| 0 U | 2.000 | .226 | 2.1435 / 2.1870 | .640 |
| s U | .985 | .204 | 2.2051 / 2.1870 | .938 |

Improved amplitude does **not** imply improved position. These are sample
maxima, not extrema of a recovered field. All peak coordinates and shifts,
including A, are in `scores.json` under load → panel → group → `results`.

### Remaining failures

On the new panel each cubic has **10 passes, 4 failures, 2 unresolved**
per layout across loads; 0, b and 1 have 9/5/2. For Hs the outer lip band
is 13.40% in P and 12.75% in U, the wall ends 10.33 and 10.66%. The wall
band spread is 9.22 and 9.99%; its large differences are not gradable.
The long inner lip **passes** on new P (8.69% vs 10.91% for 0) but on
old P, Hs and As still miss 10% at 10.025 and 10.026%; c is at 9.912%.
That cutoff crossing is much smaller than the 3.98% reference spread.

![Original probes with the new reference, no point removed](cubic-axial/old.png)

| Pair and panel, all 10 spaces × 16 groups | Pass | Fail | Unresolved |
|---|---:|---:|---:|
| N new | 94 | 46 | 20 |
| N original | 86 | 54 | 20 |
| L new | 60 | 0 | 100 |
| L original | 58 | 2 | 100 |

Do not pool the pairs or fill unresolved rows with the other reference.
The two old L failures are still H1 and A1. The exposed opening check
also fails for all ten fields: worst line VM differences about 3.65%
(P) and 4.38% (U), target <3%. The 2,220 fillet points and L4/L5
diagnostics remain in each readout; all four straight/tapered × load
spreads exceed 5%. The earlier [rim study](mixed-bezier.md) stands.

## Global response and cost

Order six, free displacement components after essential conditions.
The N0/N1 energies are 1.894385 / 1.894433 N·mm; their reactions are
4490.348 / 4490.315 N. L5 is 1.894484 N·mm / 4490.426 N. All systems
meet the 1% response tests against both N1 and L5. Satisfying the global
check does not predict the local outcome.

| Space | Free P | P energy (N·mm) | Free U | U reaction (N) |
|---|---:|---:|---:|---:|
| H0 | 168,765 | 1.89199940 | 167,447 | 4491.23754 |
| Hb | 168,765 | 1.89199939 | 167,447 | 4491.23756 |
| H1 | 166,146 | 1.89192246 | 164,828 | 4491.37841 |
| Hc | 172,257 | 1.89215650 | 170,939 | 4490.95294 |
| Hs | 169,638 | 1.89214975 | 168,320 | 4490.96557 |
| A0 | 168,117 | 1.89199936 | 166,799 | 4491.23763 |
| Ab | 168,117 | 1.89199935 | 166,799 | 4491.23764 |
| A1 | 165,714 | 1.89192243 | 164,396 | 4491.37847 |
| Ac | 171,321 | 1.89215642 | 170,003 | 4490.95314 |
| As | 168,918 | 1.89214967 | 167,600 | 4490.96575 |

H has 291 lines, A 267. The global increase of s over 0 is 873 or 801
components (0.48–0.53% across P/U; within 1%). Locally it is 10 vs 9
slots per line, +11.1%. Compared with c, s saves 2,619 / 2,403 components.
The Galerkin order of b→c, 1→s and s→c holds on both layouts and orders:
a larger space increases P energy and decreases U energy. Restricting c to
s makes the part slightly stiffer. The transfer is not stress smoothing.

Free-matrix 1-norm condition **estimates** in millions, raw and after
diagonal scaling, not bounds on the condition or the solution error. The
coordinate systems change. Timings are process observations, not a budget
comparison: unchanged blocks are cached after 0 and after c in the
respective batches; solve times exclude conditioning and assembly; some
runs overlap other work. Peak RSS is cumulative within a process.

| Field | P raw / scaled / U raw / scaled | Assembly (s) | P / U factor + solve (s) | Peak (GiB) |
|---|---:|---:|---:|---:|
| H0 | 6.676 / 2.161 / 3.982 / 1.464 | 22.19 | 32.56 / 33.17 | 4.13 |
| Hb | 6.676 / 2.161 / 3.982 / 1.464 | 7.82 | 35.21 / 37.04 | 4.16 |
| H1 | 6.542 / 2.192 / 3.882 / 1.449 | 8.80 | 31.47 / 28.40 | 4.16 |
| Hc | 6.851 / 2.700 / 4.114 / 1.786 | 30.21 | 48.58 / 25.99 | 4.27 |
| Hs | 6.717 / 2.557 / 4.015 / 1.690 | 12.04 | 45.97 / 26.28 | 4.33 |
| A0 | 6.646 / 2.155 / 3.962 / 1.426 | 25.71 | 31.78 / 37.98 | 4.11 |
| Ab | 6.646 / 2.155 / 3.962 / 1.426 | 9.91 | 31.45 / 31.44 | 4.16 |
| A1 | 6.522 / 2.188 / 3.869 / 1.446 | 8.53 | 29.83 / 30.45 | 4.16 |
| Ac | 6.807 / 2.690 / 4.085 / 1.779 | 27.58 | 38.73 / 28.90 | 4.27 |
| As | 6.684 / 2.548 / 3.992 / 1.685 | 10.10 | 25.06 / 19.58 | 4.27 |

The scaled estimate rises for s relative to 0; there is no stability or
runtime improvement claim. Among the 16 new systems the maximum relative
free residual was 5.02e−13 or less, imbalance ≤1.46e−13, work discrepancy
≤4.78e−14, affine error ≤5.08e−13. Clamp displacement was zero and maximum
relative U trace error ≤1.78e−15, with free tangential motion. All sampled
determinants positive. q6 volume 166926.145551 mm³, loaded area 3066.947011
mm². The archived map checks still apply; integration points are not a
regularity proof. The largest q4/q6 global variation was 0.000304%, the
largest group tensor variation 0.00913% or less (limits 0.1%, 1%).

## Physical traces after solving

Area-weighted RMS traction jumps (MPa), order five per face coordinate on
all 18,354 H / 18,302 A interior faces. Lateral refers to internal plug
sides. Mantle refers to its 136 contacts with the surrounding material.
The last column is a sampled maximum on the 17,582 remaining faces.

| Layout, load | Selected | Lateral | Mantle | Remaining | Remaining peak |
|---|---:|---:|---:|---:|---:|
| H0 P | .12430 | .06578 | .45640 | .08040 | 5.155 |
| Hc P | .05509 | .07709 | .47971 | .08045 | 5.206 |
| Hs P | 9.07e−14 | .07644 | .47666 | .08049 | 5.219 |
| A0 P | .12430 | .06621 | .45626 | .08040 | 5.155 |
| Ac P | .05510 | .07768 | .47950 | .08045 | 5.206 |
| As P | 7.55e−14 | .07701 | .47645 | .08049 | 5.219 |
| H0 U | .12841 | .06117 | .49432 | .13110 | 11.440 |
| Hc U | .05755 | .07301 | .52102 | .13118 | 11.440 |
| Hs U | 7.53e−14 | .07224 | .51728 | .13120 | 11.440 |
| A0 U | .12840 | .06158 | .49414 | .13110 | 11.440 |
| Ac U | .05752 | .07360 | .52078 | .13118 | 11.440 |
| As U | 6.84e−14 | .07281 | .51704 | .13120 | 11.440 |

Selected joins only. W = ½ σ:ε; J = ½ [σ]:[ε] forms the differences
**before** contracting. Both have units of MPa. Full group integrals,
peaks and positions: [H](cubic-axial/H-jumps.json), [A](cubic-axial/A-jumps.json).

| Field | Strain RMS | W jump RMS | Mean J | Peak traction jump (MPa) |
|---|---:|---:|---:|---:|
| Hc P | 7.94e−7 | 2.23e−7 | 2.25e−8 | .275 |
| Hs P | 9.97e−19 | 9.42e−20 | 4.50e−32 | 6.83e−13 |
| Ac P | 7.94e−7 | 2.23e−7 | 2.25e−8 | .275 |
| As P | 8.51e−19 | 5.91e−20 | 3.19e−32 | 6.51e−13 |
| Hc U | 8.18e−7 | 9.32e−8 | 2.41e−8 | .245 |
| Hs U | 1.19e−18 | 2.05e−19 | 4.76e−32 | 4.85e−13 |
| Ac U | 8.18e−7 | 9.31e−8 | 2.41e−8 | .254 |
| As U | 1.09e−18 | 1.12e−19 | 3.96e−32 | 4.50e−13 |

Largest cubic field displacement gap ≤6.14e−18 mm. At the independent
face rule all incident columns match to ≤7.63e−14 in value and selected
s gradients to ≤5.93e−13; jump identity residual ≤1.93e−17. This tests the
implementation of the face construction, not accuracy against a reference.
The C⁰ cubic already more than halves the RMS axial defect. Making it C¹
removes that defect. Both cubics **increase** lateral and mantle RMS vs
0; s slightly reduces those vs c. Attribution to the C¹ constraint alone
would therefore be incorrect. The mantle and outer lip merit a separate
study, not an automatic increase in the number of smooth faces.

## Reproduction

[Manifest](cubic-axial/SHA256SUMS). The fitted and independent archives
are self-contained for scoring, with the original quadratic vectors kept
in [their own archive](axial-floor-fem/). For the fitted commands use the
[existing environment](axial-floor-fem.md#reproduction) from the project
root. Only the optional full re-solve needs the SPD backend. The first
check below after the manifests uses only NumPy, not the solver or the
primary score implementation.

```bash
export E=$PWD/scripts/experiments
export T=$E/recipe_trace O=$PWD/docs/results/floor-oracle D=$PWD/docs/results/cubic-axial
export PYTHONPATH=$T:$E/recipe_field:$E/recipe_hex:$E:$PWD
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=4 OMP_NUM_THREADS=4
for a in "$D" "$O" docs/results/axial-floor-fem; do (cd "$a" && sha256sum -c SHA256SUMS); done
python -s "$T/cubic_verify.py" "$O" "$D"
python "$T/cubic_score.py" "$D" "$O" --check
```

To regenerate from displacement coefficients use an empty folder. For a
fresh solve, replace the `cp` of cubic coefficients and JSON by the
commented loop. Do not mix regenerated timings with the archived runs.

```bash
export R=$PWD/build/cubic-replay
mkdir -p "$R"
cp "$O/sites.npz" "$R/"
cp "$D"/??[PU][46].{json,npz} "$R/"
# for k in H A; do for q in 6 4; do python "$T/cubic_solve.py" "$k" "$q" "$R"; done; done
for k in H A; do
  python "$T/cubic_audit.py" "$R" "$k"
  python "$T/cubic_read.py" "$R" "$k" jumps
  python "$T/cubic_read.py" "$R" "$k" fields
done
python "$T/cubic_score.py" "$R" "$O"
python -s "$T/cubic_plot.py" "$R"
(cd "$R" && sha256sum -c "$D/SHA256SUMS")  # same environment, saved coefficients only
```

`[HA][cs][PU][46].npz:u` stores coefficient vectors including constrained
components. `*-stress.npz` stores coordinates, raw floor tensor `near`,
floor displacement `u`, opening and rim stress arrays including all
quadratic controls. `scores.json` reports fractions, not percentages.
N0/N1 and L4/L5 use identical physical probes. The combined locator
(floor plus regression points) found 106 prism hits in A; maximum
physical inversion discrepancy ≤8.28e−14 mm on either mesh. None dropped.

### Checks by revision

* Joint protocols `14f14ba6`; cubic solve `5a787c59`, readback `28313a4f`,
  comparison `5247441b`, before opening fitted A/turn results. Independent
  archive `7bdc96be`. At `d3cc4cfe`, 34 tests (`python -m unittest -q
  test_axial test_traces test_floor_prisms test_rim test_imposed test_oracle
  test_cubic`), `make check`, `make check-published-geometry` (67 fresh
  gallery builds, 255/255 recipe replays) passed. Two clean readbacks from
  the archived coefficients produced identical tensors, jumps and scores.
* `86e4c140` adds presentation and a stand-alone check; Ruff lint and
  format, replay of the three figures, score, 83 + 16 + 87 file hashes,
  independent point metric and 640-verdict recomputation passed. These
  640 rows are comparisons across two references, **not** independent trials.

[Stop and options](../blockers/2026-12-20-cubic-axial.md).
