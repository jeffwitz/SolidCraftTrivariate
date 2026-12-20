# Two-sided transverse enrichment at the blind floor

**Claim · 2026-12-20 · Do not adopt this construction as the default.**
[Locked experiment](transverse-mantle-protocol.md) `9f6b318f`, after
[the axial comparison](cubic-axial.md) `e0a9f061`. Constructor, reader and
scorer `5d7b1d98` before opening fitted results. [Data and figures](transverse-mantle/).

Adding transverse functions on both sides of the plug brings the **central
outer lip** below 10% tensor difference on the new panel under both loads.
It does so on neither earlier panel. In all 24 target comparisons (four
new fields × two loads × three panels) the tensor is closer to **both**
graded FEM fields than its own axial parent, but **none** of those gains
exceeds the two FEM fields' disagreement on both comparisons. The mantle
traction jump **increases** in every case. The axial C¹ joints still work.
No change to the CAD, production defaults, immersed controls, THB or paper.

![Three separate comparisons of the outer lip on A](transverse-mantle/target.png)

## What changed

Same C5, homogeneous linear elasticity (70,000 MPa, ν=.33), base clamped.
P: top −1 MPa, measure strain energy. U: no pressure, prescribe top z travel
−0.001235415760227482 mm with free slip, measure absolute vertical reaction.
The region behind the blind floor is the *plug*. Its lateral interface
with the surrounding material is the *mantle*, not a physical free wall.
The lip is the re-entrant edge where the floor meets the pocket wall.

* H: all 6,574 hexes. A: 6,542 hexes and 16 prisms at the turns. No
  geometric modification. Geometric validity and map regularity rely on
  the [original](recipe-cross-web.md) and [mixed](blind-floor-prisms.md)
  constructions. The sampled determinants below are integration diagnostics,
  not new geometric certificates. Analysis qualification **fails**.
* `0` is original quadratic C⁰. `c` and `s` are the axial cubic C⁰ and
  selectively C¹ controls. `d = c + transverse modes`; `e = s + the same
  transverse modes`. Only `s` and `e` require a continuous physical gradient
  at the three joins in the plug (192 quads on H; 168 quads and 12 triangles
  on A). The mantle and all other interfaces require C⁰ only. No selection
  by solved stress. No smoothing or projection of the output stress.
* 16 new whole-solid systems: H/A × d/e × P/U × q6/q4, q6 primary, as
  before including the Duffy rule on wedges. Reread 24 archived control
  systems (0, c, s). Re-evaluated **eight independent FEM fields**, not
  new FEM solves: quadratic tetrahedral N0/N1 graded at the lip plus
  historical L4/L5, each in P and U. Keep these pairs separate. The FEM
  geometry is independent and not identical to the fitted geometry.

![Actual footprint on A and local section showing the three enriched regions](transverse-mantle/placement.png)

## Construction and checks before interpreting stresses

[Implementation](../../scripts/experiments/recipe_trace/mantle.py). Use all
34 footprint edges, not just the straight band. For every incident section
on each side add an oriented odd cubic on the lip edge and on each departing
edge, and a section interior mode. Merge by vertex incidence, not position
rounding. Close the trace in **all** incident cells, including the wall-side
interval in front of the floor. Reject ambiguous sections, incompatible
incidence, prescribed faces or invalid anchors. The 102 touched cells are
34 plug (including four prisms on A), 34 outer, 34 wall-side. No changes to
boundary conditions or load faces.

In reference coordinates an edge mode has trace `5·4u(1−u)(u−1/2)` in
its common oriented parameter. On a quad multiply by the corresponding
transverse Q2 nodal factor. For its interior mode use the middle transverse
factor and the parameter running away from the mantle, not a physical
normal. A triangle uses `5·4λiλj(λj−λi)/2` on an oriented edge and
`27λ0λ1λ2` inside. The edge restrictions agree between triangles and quads.
Opposite edges and the other triangle edges see zero. These enrichments
vanish on the section's old nodal grid; they are not a full degree upgrade.

Use the local interval parameter `t` from the plane toward each incident
side. Multiply each section function by

```text
B(t) = (1 + 2t)(1 − t)²          D(t) = 6t(1 − t)².
```

Only B carries a value on the floor plane; D controls a separate slope
on each material side there. Both functions and both derivatives vanish
at the remote end. Thus there is no new gradient defect at the first
axial join or beyond, for regular maps. On the lateral faces both factors
use the same oriented clock on the two neighbours. No normal relation is
introduced across the mantle. Subtract the corresponding surplus shape
from a common free vertex function: the new amplitude is the difference
between its coefficient and the anchor. Copying the anchor gives back the
parent, including the existing affine correction. This is a change of
coordinates, not a fit to any known solution.

Independence in this construction follows by restriction. If the total
field vanishes, first read off all old Q2 nodal values (the new shapes
and axial remainders vanish there). The vertex fits and their corrections
then vanish. All the new transverse functions vanish on the transverse
nodal lines, so on the plug lines the remaining axial coefficients are
zero, including any dependent exterior extensions. What remains on each
section edge is its one oriented odd mode times the two interval factors.
Restriction to that edge kills the interior modes; independence of B and
D forces the edge coefficients to vanish. The single nonzero interior
shape per enriched tile then recovers its two slots in the same way.
This argument uses the parent space and the admitted incident clocks,
not a general result on arbitrary multi-patch geometry.

* 34 common lip, 68 departing-edge and 68 interior section modes. One
  plane slot per entity and 272 incident-side slots give **442 scalar
  functions**, or **1,326 free components**, per enriched field. New
  scalar supports on 1/2/3/4 cells: 170/204/34/34 respectively.
* Distinct scalar columns meeting the 102-cell patch, including traces
  and stencils: H c→d 1,944→2,386; H s→e 2,026→2,468; A c→d
  1,888→2,330; A s→e 1,964→2,406. These are **not** dimensions with
  exterior values fixed. A small global budget is a substantial local one.
* The embeddings c ⊂ d and s ⊂ e copy anchors; e ⊂ d uses s ⊂ c and
  the identity on the common slots. The two paths commute. Maximum
  sampled transfer defect in values and physical gradients ≤3.42e−15;
  the zero nodal values and remote first jets were reproduced exactly
  in the checks. No assertion about a hierarchy or truncation.
* All internal interfaces (18,354 H, 18,302 A), q5: maximum sampled
  column trace defect ≤7.63e−14, e selected gradient defect ≤5.93e−13,
  solved displacement gap ≤6.07e−18 mm. See [H audit](transverse-mantle/H-audit.json),
  [A audit](transverse-mantle/A-audit.json) and jump files below.

## Reference and local verdict

The three 1,632-site panels are disjoint. Only `reserve` is new. The two
prior panels are regressions; no scores from the earlier work are replaced.
At each station use an inward section offset and a depth measured behind
the floor. Inner lip, outer lip and wall use `(d,d)`, `(−d,d)` and `(−d,−d)`
respectively. The two d values per panel are **component offsets**, not
Euclidean radii. Stations along the 34 arcs also differ. No experiment here
varies only the distance, and no point lies on the singular edge.

For each group, pool tensor components and sites before forming the
relative Frobenius norm. Apply the same relative 2-norm separately to raw
von Mises (VM). A graded tensor spread `||N0−N1||/||N1|| > 5%` leaves the
group unresolved. Otherwise both differences to N1 must be ≤10% and
neither may increase by >2 percentage points vs 0 **or** the corresponding
parent. A separate gain test requires smaller tensor differences to N0
and N1, by more than their spread on both for a separated result. This is
a prespecified discrimination rule, **not** a confidence interval or a
bound on the continuum error. No transfer of verdicts across panels.

### Target: central outer lip, 208 sites per panel and load

Percentages for A. H has the same rounded e target results at two decimals.

| Panel (d in mm) | Load | N spread | 0 | c → d | s → e | VM s → e | e local |
|---|---|---:|---:|---:|---:|---:|---|
| New (.43, .74) | P | 2.80 | 13.94 | 11.38 → 9.30 | 11.63 → 9.45 | 6.01 → 6.37 | pass |
| New | U | 2.60 | 13.64 | 10.77 → 9.27 | 11.06 → 9.49 | 6.52 → 6.70 | pass |
| Prior holdout (.38, .79) | P | 2.95 | 15.07 | 13.16 → 11.01 | 13.40 → 11.14 | 7.10 → 7.38 | **fail** |
| Prior holdout | U | 2.74 | 14.70 | 12.46 → 11.03 | 12.75 → 11.23 | 7.54 → 7.68 | **fail** |
| Original (.32, .86) | P | 3.32 | 17.02 | 16.19 → 13.82 | 16.40 → 13.91 | 8.66 → 8.76 | **fail** |
| Original | U | 3.07 | 16.47 | 15.33 → 13.89 | 15.58 → 14.03 | 9.00 → 9.05 | **fail** |

As → Ae on the new sites: P gain 2.15 points vs N0 and 2.18 vs N1;
U gain 1.55 and 1.57 points. Both fall short of the spread. The same
direction of change for the unconstrained cubics rules out attributing
the target crossing to C¹. L4/L5 cannot judge this target on **any**
panel. A smaller tensor difference does not imply a smaller VM difference.

| New target, sampled VM peak (MPa) | N1 | As | Ae | Distance from N1 peak site, As / Ae (mm) |
|---|---:|---:|---:|---:|
| P | 3.036 | 2.860 | 2.831 | 1.607 / 1.607 |
| U | 3.061 | 2.815 | 2.816 | 1.482 / 1.482 |

The peak location did not improve. Relative displacement differences on
these sites decrease from .571 to .536% (P) and .422 to .417% (U).

### All groups, including the turns

![New sites and both controls on H and A](transverse-mantle/reserve.png)

[Original sites](transverse-mantle/old.png) · [prior holdout](transverse-mantle/fresh.png)
· [full precision, all four FEM fields and both orders](transverse-mantle/scores.json).

| Enriched fields only, d/e × H/A × P/U | N pass / fail / unresolved | Closer to both graded fields than parent / resolved | Separated | L pass / fail / unresolved |
|---|---:|---:|---:|---:|
| New | 56 / 0 / 8 | 48 / 56 | 0 | 28 / 0 / 36 |
| Prior holdout | 48 / 8 / 8 | 51 / 56 | 0 | 24 / 0 / 40 |
| Original | 48 / 8 / 8 | 52 / 56 | 0 | 24 / 0 / 40 |

The N total is **152 pass, 16 fail, 24 unresolved**. All failures are
on the two regression panels at the central outer lip. All unresolved
rows are on the central wall (new N spread 7.46% P and 8.04% U). Large
Ae differences there, 26.62% P and 33.10% U, remain visible, not ranked.
The new wall ends improve on A from 10.30 to 8.01% P and 10.51 to 8.16%
U (s → e). The inner lip and layer gates are retained. The N1 tensor
differences for H vs A differ by at most .115 percentage point across
all d/e comparisons, not evidence that prisms are more accurate.

**Cost to the interior.** On the new central layer sites As → Ae goes
3.39 → 4.11% P and 2.39 → 2.85% U, while A0 gives 4.34 and 3.01%.
For the previous holdout, where the axial study found its large gain,
As → Ae goes 3.25 → 3.38% P and 2.25 → 2.33% U (A0 6.56 and 4.52%).
The axial gains are not uniformly preserved. Ad has a smaller central
layer tensor difference than Ae on the new panel (3.11 and 2.15%), but
more unknowns and nonzero axial jumps. Do not rank all spaces by one
observable. These are paired diagnostics, not independent trials.

## Mechanical response and resource gate

| Field | P free | P energy (N·mm) | P vs N1 (%) | U free | U reaction (N) | U vs N1 (%) |
|---|---:|---:|---:|---:|---:|---:|
| N1 | 1,021,743 | 1.894433 | — | 1,012,173 | 4490.315 | — |
| H0 | 168,765 | 1.891999 | −.12845 | 167,447 | 4491.238 | +.02054 |
| Hc | 172,257 | 1.892157 | −.12015 | 170,939 | 4490.953 | +.01420 |
| Hd | 173,583 | 1.892325 | −.11126 | 172,265 | 4490.705 | +.00868 |
| Hs | 169,638 | 1.892150 | −.12051 | 168,320 | 4490.966 | +.01449 |
| He | 170,964 | 1.892321 | −.11148 | 169,646 | 4490.713 | +.00887 |
| A0 | 168,117 | 1.891999 | −.12845 | 166,799 | 4491.238 | +.02054 |
| Ac | 171,321 | 1.892156 | −.12016 | 170,003 | 4490.953 | +.01421 |
| Ad | 172,647 | 1.892325 | −.11126 | 171,329 | 4490.705 | +.00868 |
| As | 168,918 | 1.892150 | −.12051 | 167,600 | 4490.966 | +.01449 |
| Ae | 170,244 | 1.892321 | −.11148 | 168,926 | 4490.714 | +.00887 |

The ≤1% **global free dimension** gate is against each cubic parent:
+.7698 to +.7912%. Versus c and 0,
respectively: He P −.751%, +1.303%; U −.756%, +1.313%; Ae P −.629%,
+1.265%; U −.634%, +1.275%. This does **not** meet a 1% budget vs 0.

| New q6 | Hager 1-norm estimates, raw / diagonally scaled, P (millions) | U (millions) | Assembly s | Factor P / U s | Peak GiB |
|---|---:|---:|---:|---:|---:|
| Hd | 15.63 / 3.56 | 9.41 / 2.50 | 23.46 | 46.69 / 44.83 | 4.39 |
| He | 15.32 / 3.42 | 9.18 / 2.37 | 9.79 | 50.35 / 51.78 | 4.48 |
| Ad | 15.53 / 3.47 | 9.34 / 2.43 | 21.92 | 41.40 / 51.04 | 4.45 |
| Ae | 15.24 / 3.31 | 9.13 / 2.30 | 8.64 | 47.20 / 57.14 | 4.45 |

Condition estimates increase (As P 6.68 / 2.55, U 3.99 / 1.68 million).
They are basis dependent and not exact eigenvalue ratios. Assembly reuses
unchanged blocks for e after d. Concurrent runs, cached assembly and
process high-water marks preclude a timing or equal-memory ranking.
All numerical, boundary, nested ordering and global response gates pass at
the specified orders; max relative q4/q6 response change .000306% and
max grouped tensor change .03476%. Differences to L5 stay below .115%.
Across the 16 runs: sampled det ≥.03014, affine defect ≤8.95e−13, residual
≤1.49e−12, imbalance ≤1.86e−13, work error ≤5.38e−14, prescribed travel
error ≤1.78e−15 mm. The independent historical opening VM lines **still
fail** for all ten fields (worst up to 3.66% P, 4.38% U vs 3%). The
2,220 rim probes are retained; L4/L5 disagree by >5% in both groups on
both loads, so no qualification there.

## Where the jumps went

Area-weighted traction RMS (MPa). Same 136 mantle faces (711.57 mm²)
on A; the four groups partition the complete set of internal faces.
[H raw jumps](transverse-mantle/H-jumps.json) · [A raw jumps](transverse-mantle/A-jumps.json).

| A | Axial P / U | Lateral plug P / U | Mantle P / U | Remaining P / U |
|---|---:|---:|---:|---:|
| 0 | .12430 / .12840 | .06621 / .06158 | .45626 / .49414 | .08040 / .13110 |
| c | .05510 / .05752 | .07768 / .07360 | .47950 / .52078 | .08045 / .13118 |
| d | .04092 / .04465 | .03875 / .03734 | .53702 / .58288 | .07861 / .13023 |
| s | <1e−12 | .07701 / .07281 | .47645 / .51704 | .08049 / .13120 |
| e | <1e−12 | .03700 / .03512 | .53630 / .58175 | .07860 / .13022 |

He and Hd also fail the mantle gate (.53640/.58186 and .53712/.58299
vs Hs .47666/.51728 and Hc .47971/.52102, and above H0). All four e
solutions retain axial continuity: max sampled traction jump ≤6.92e−13
MPa, strain RMS jump ≤1.19e−18, W RMS jump ≤2.05e−19 MPa, mean J ≤4.77e−32
MPa. On the **mantle** As → Ae increases W RMS jump 2.228e−5 → 2.807e−5
MPa P, 2.322e−5 → 2.861e−5 MPa U and mean J 1.868e−6 → 2.104e−6 MPa P,
2.067e−6 → 2.396e−6 MPa U. Here W = σ:ε/2 and J = [σ]:[ε]/2. The sampled
mantle traction peak increases from 2.830 to 3.356 MPa P and 2.861 to
3.336 MPa U. The same signs of the RMS changes with C⁰ rule out a simple
explanation in terms of imposing C¹. Neither the jump nor the off-interface
FEM discrepancy alone measures the true error near the edge.

## Reproduction

[Manifest](transverse-mantle/SHA256SUMS). From the repository root in the
[existing fitted environment](axial-floor-fem.md#reproduction), the first
Python command requires only NumPy. No large external FEM vectors are
needed to verify the point data or to repeat the primary scoring.

```bash
export E=$PWD/scripts/experiments T=$PWD/scripts/experiments/recipe_trace
export PYTHONPATH=$T:$E/recipe_field:$E/recipe_hex:$E:$PWD
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=3 OMP_NUM_THREADS=3
export V=$PWD/docs/results/transverse-mantle G=$PWD/docs/results/floor-oracle
for a in "$V" "$G" docs/results/{axial-floor-fem,cubic-axial}; do (cd "$a" && sha256sum -c SHA256SUMS); done
python -s "$T/mantle_verify.py" "$V"
python "$T/mantle_score.py" "$V" --check
```

To replay from coefficients in a clean folder use the following. Replace
`cp` of d/e vectors and run records by the commented loop for new solves
(SPD backend required; do not compare fresh timings bytewise). To re-read
external FEM vectors instead of copying point data, use the NGSolve
interpreter `$NGPY` and `$SWEEP` of the [reference](floor-oracle.md#reproduction).

```bash
export R=$PWD/build/transverse-replay
mkdir -p "$R"
python "$T/mantle_sites.py" "$R"
cp "$V"/{fem.npz,fem.json,N[01][PU].npz} "$R/"
# PYTHONPATH=$E/crossed_localization:$PYTHONPATH:$PWD/scripts:$PWD/tests/references "$NGPY" "$T/mantle_sites.py" "$R" "$SWEEP"
cp "$V"/[HA][de][PU][46].{json,npz} "$R/"
# for k in H A; do for q in 6 4; do python "$T/mantle_run.py" "$R" "$k" "$q"; done; done
for k in H A; do
  python "$T/mantle_audit.py" "$R" "$k"
  python "$T/mantle_run.py" "$R" "$k" fields
  python "$T/mantle_run.py" "$R" "$k" jumps
done
python "$T/mantle_score.py" "$R"
python -s "$T/mantle_plot.py" "$R"
(cd "$R" && sha256sum -c "$V/SHA256SUMS")
```

* At `5d7b1d98`, `python -m unittest -q test_axial test_traces
  test_floor_prisms test_rim test_imposed test_oracle test_cubic test_mantle`
  passed (38 tests, including 50 seeded transformed joints, projections,
  rank, trace and refusal checks). `make check` and `make check-published-geometry`
  passed (67 fresh builds and 255/255 recipe replays). Both older scoring
  paths were replayed unchanged. The locator verified all 4,896 sites with
  no removal or shifts. Fitted inversion error ≤8.28e−14 mm, 149 prism
  hits including legacy controls; four FEM inversions ≤3.98e−14 mm after
  strict ownership checks. All old readings matched to 1e−8 absolute.
* At `204ef51f` the NumPy-only verifier matched 960 comparisons to 0,
  384 parent and 384 combined decisions across both FEM pairs. Replaying
  from the saved coefficients and independent FEM vectors reproduced the
  86 non-figure files (including copied solve records). Matplotlib 3.10.9
  vs 3.6.3 initially gave five different PNG hashes; the isolated `-s`
  environment with 3.6.3 reproduced all five identically. All 91 files
  and all 277 checksums including the three source archives verified.
  Ruff lint and format passed on the eleven touched Python files.

[Stop and owner options](../blockers/2026-12-20-transverse-mantle.md).
