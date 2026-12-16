# Result: knot-split volume moments for the physical C¹ field

Protocol: [knot-split-quadrature-protocol.md](knot-split-quadrature-protocol.md)
(frozen in `2fe502cd`, Amendment 1 in `e2188032`, both before any metric).
Base `b55ace58`. Data: [knot-split-quadrature/](knot-split-quadrature/).

## Outcome

**H is rejected.** Two gates failed:

* **Gate 1 fails on the held-out crossed cut.** No split configuration
  reaches the current rule's E_mom at q = 16 with a tenth of its points,
  against either reference. The pocket passes it.
* **Gate 2 fails on both cases.** R1 and R2 differ by 1.6e-2 (pocket) and
  1.9e-1 (crossed cut) in E_mom, against the required 1e-6.

Failed gates stay failed. The measurements still separate two parts of the
rule, which behave in opposite ways:

* **Separable cells:** the physical product split works. These cells carry
  99.16% of the pocket volume and 76.67% of the crossed-cut volume.
* **General cells:** the parameter-space height split is defective by
  design. It misplaces volume between voxels.

The gate measures the worst voxel, and every worst voxel lies next to a
general cell.

Downstream, strain energies agree with R1 as follows:

* binned q ≥ 8 and split q8: within 8e-6;
* binned q4: −6.2e-6 (pocket) and −9.4e-5 (crossed cut);
* split q2–q4: worse, up to 5.8e-4 (pocket) and 2.2e-3 (crossed cut).

The moment metric overstates what the stiffness sees; see "Why the
downstream metrics barely move".

## Setup

* Python 3, NumPy, binary64, on one core of a two-core cloud container.
  Wall times are observations only.
* Certified spans come from the `physical-grid-cells` example built at the
  base commit.
* Pocket grid: [16, 16, 14], h = 0.5 mm, 3584 voxels, 13 cells.
* Crossed cut: count 21, grid [13, 21, 13], h ≈ 3.8 mm, 3549 voxels, 622 cells.
* "Points" counts equivalent tensor points for separable cells, as Amendment
  1 defines. "evals" counts actual map evaluations.

E is in voxel volumes. Each table splits E_mom over three voxel sets:

* all voxels;
* "gen": voxels touched by at least one non-separable cell (pocket 252,
  crossed cut 1111);
* "sep": voxels touched only by separable cells (pocket 3320, crossed cut 2174).

The voxel sets are a diagnostic added after the protocol. They do not enter
the gates.

## Reference agreement

| Case | Pair | E_mom all | gen | sep |
|---|---|---|---|---|
| pocket | R1 vs R2 ×4 q10 | 3.0e-2 | 1.8e-2 | 3.0e-2 |
| pocket | R1 vs R2 ×8 q10 (frozen R2) | 1.6e-2 | 7.6e-3 | 1.6e-2 |
| crossed | R1 vs R2 ×2 q12 (frozen R2) | 1.9e-1 | 1.9e-1 | 1.0e-1 |
| crossed | R1 vs R2 ×4 q10 (added) | 1.8e-1 | 1.8e-1 | 5.3e-2 |

The two references do not agree. In separable-only voxels, the binned
sequence approaches R1 as the panels are refined, at roughly first order in
the refinement factor:

* pocket: 8.1e-2 (current q16), 3.0e-2 (×4), 1.6e-2 (×8);
* crossed cut: 1.4e-1 (q16), 1.0e-1 (×2), 5.3e-2 (×4).

This is the independent support for the separable path. In general-touched
voxels of the crossed cut, the binned sequence does not approach R1. There,
R1 is the wrong one (next section).

Total volumes, in mm³:

| Case | Binned, all orders | R1 | Post-hoc ramp, highest q |
|---|---|---|---|
| pocket | 455.139792570 | 455.139785542 | 455.139792559 (q8) |
| crossed | 166928.990218187 | 166929.018292505 | 166928.990218603 (q8) |

The binned total is a plain Gauss rule on each chart and needs no binning,
so it is the most accurate total here. The pocket README gives 455.13979 mm³.

Gate 2 could never pass with a binned R2. At the observed rate, an agreement
of 1e-6 would need about 10⁴ times more panels. This was a design error in
the protocol. It does not change the verdict.

Amendment 1 estimated that ×8 at q10 on the crossed cut would need about
10¹¹ points. The measured q16 rule has 4.5e7 points, so ×8 at q10 is about
5.6e9 points. The estimate was wrong by about 20×. The frozen ×2 at q12 was
run as stated, and ×4 at q10 was added.

## Gate 1

The gate threshold is the current rule's E_mom at q16. Split configurations
must stay within a tenth of its points.

| Case | Reference | Current q16 E_mom | Points | Passing split configurations |
|---|---|---|---|---|
| pocket | R1 | 8.1e-2 | 42,844,160 | q4 (627,480 points, 4.4e-2), q6 (2,117,736 points, 1.6e-2) |
| pocket | R2 ×8 | 9.4e-2 | 42,844,160 | q3 (264,675 points, 9.0e-2), q4 (4.7e-2), q6 (2.1e-2) |
| crossed | R1 | 2.1e-1 | 44,752,896 | none |
| crossed | R2 ×2 | 1.3e-1 | 44,752,896 | none |

Depth 8 and depth 12 give identical moments on the pocket. On the crossed
cut they differ only in the general cells.

## Errors by voxel set and downstream

Selected runs. The full tables are in the JSON files.

Pocket:

| Run | Points | evals | vs R1: all / gen / sep | vs R2 ×8: all | ΔE/E_R1 | max Δu/u | Strong set |
|---|---|---|---|---|---|---|---|
| R2 ×8 q10 | 5.36e9 | 5.36e9 | 1.6e-2 / 7.6e-3 / 1.6e-2 | 0 | 3.3e-8 | 3.6e-3 | equal |
| current q4 | 669,440 | 669,440 | 4.8e-1 / 1.5e-1 / 4.8e-1 | 4.9e-1 | −6.2e-6 | 4.8e-3 | equal |
| current q16 | 42.8e6 | 42.8e6 | 8.1e-2 / 3.0e-2 / 8.1e-2 | 9.4e-2 | 2.0e-6 | 3.6e-3 | equal |
| split q3 | 264,675 | 23,521 | 8.8e-2 / 8.8e-2 / 3.2e-4 | 9.0e-2 | 5.6e-5 | 4.5e-2 | equal |
| split q4 | 627,480 | 47,358 | 4.4e-2 / 4.4e-2 / 4.9e-5 | 4.7e-2 | 3.7e-6 | 8.3e-2 | equal |
| split q8 | 5.02e6 | 275,290 | 8.5e-3 / 8.5e-3 / 3.6e-6 | 1.6e-2 | 5.5e-8 | 4.0e-3 | equal |

Crossed cut:

| Run | Points | evals | vs R1: all / gen / sep | vs R2 ×2: all | ΔE/E_R1 | max Δu/u | Strong set |
|---|---|---|---|---|---|---|---|
| R2 ×4 q10 | 6.99e8 | 6.99e8 | 1.8e-1 / 1.8e-1 / 5.3e-2 | 9.2e-2 | −3.1e-6 | 3.2e-3 | equal |
| current q4 | 699,264 | 699,264 | 6.3e-1 / 4.4e-1 / 6.3e-1 | 6.6e-1 | −9.4e-5 | 1.3e-2 | equal |
| current q16 | 44.8e6 | 44.8e6 | 2.1e-1 / 2.1e-1 / 1.4e-1 | 1.3e-1 | 7.7e-6 | 2.9e-3 | equal |
| split q3 d12 | 563,019 | 387,626 | 1.8 / 1.8 / 1.2e-3 | 1.7 | not solved | — | differs |
| split q4 d12 | 1.33e6 | 845,411 | 4.2e-1 / 4.2e-1 / 4.8e-4 | 3.7e-1 | 2.2e-3 | 7.5e-2 | equal |
| split q8 d12 | 10.7e6 | 5.91e6 | 3.5e-1 / 3.5e-1 / 3.3e-5 | 2.6e-1 | 3.3e-6 | 9.4e-3 | equal |

All pocket runs were solved. On the crossed cut, solves were limited to the
listed runs and a few others to save time; the JSON lists them in
`solved_runs`. Every crossed-cut solve took about 12 s.

## Diagnosis of the general cells

On the crossed cut, general cells give voxel volumes up to 1.17 voxel
volumes, which is impossible. Their total still matches the binned total
to 1e-6 mm³ (38,965.98989 mm³), and no split point lies outside its
assigned voxel (checked on 40 cells). So volume is conserved but moved
between voxels.

At the worst voxel (index [9, 8, 5]), the split rule at q8 gives 0.734 voxel
volumes and the binned rules give 0.99. The two height boxes that make the
difference have bases spanning about 2.7 × 3.7 voxels, crossed by 7 planes.
A brute-force check of each box restricted to that voxel (24³ sub-boxes × 4³
points, binned) gives:

| Box | Split q8 | Brute force |
|---|---|---|
| first wide box | 0.344 | 0.493 |
| second wide box | 0.165 | 0.294 |

Boxes spanning one voxel or less agree with the brute force, for example
0.0080 against 0.0080.

The reason is that one-level Saye needs each voxel's outer integrand to be
smooth over the base. Here it is kinked where a root leaves a line, or
where roots of planes of different axes reorder. It is also supported on a
small part of a wide base, so q × q Gauss points sample it poorly. The
module docstring stated, before the runs, that these outer kinks were not
split. Their size was not anticipated. On the pocket the same defect stays
at 1e-2 because the general boxes are narrow.

## Post-hoc variants (exploratory, not tests of H)

These were designed after the measurements above, including the held-out
case, so they carry no claim weight.

1. **`ramp`, separable cells.** The cubic substitution x = a + (b − a)(3s² −
   2s³) on each outer slice removes the square-root chord at vertical
   tangents. In separable-only pocket voxels, against a q16 ramp reference:

   | Rule | q3 | q4 | q6 | q8 | q10 |
   |---|---|---|---|---|---|
   | ramp | 1.7e-2 | 1.8e-3 | 2.5e-5 | 6.5e-7 | 1.3e-8 |
   | frozen | 3.3e-4 | 5.2e-5 | 1.6e-5 | 6.1e-6 | 2.5e-6 |

   The frozen column comes from an earlier run against a q14 reference. The
   substitution makes convergence geometric but is worse at low order.
   Totals with it match the binned totals to 2e-9 mm³ (pocket q6) and
   4e-7 mm³ (crossed q8).
2. **Voxel-span limit, general cells.** Height boxes were restricted to at
   most two voxels per axis. On the crossed-cut general cells, against
   binned ×2 q12: 2.6e-1 at q4 and 1.3e-1 at q8. The maximum voxel volume
   was still above 1. Not fixed.
3. **Saye's condition, general cells.** A height split was allowed only if
   every crossing plane belongs to one axis and separates the two faces
   normal to d. At q4: 6.8e-2, which is within the reference's own error.
   The cost was 6.06e6 points in 175 s for the general cells alone, and 9.7%
   of their volume fell back to binning. q8 did not finish in 10 minutes.
   Not competitive.

A correct general path needs Saye's full recursion: face restrictions, and
for planes of different axes, the resultant terms of the multi-component
version (Saye, J. Comput. Phys. 448 (2022) 110720). None of that is
implemented here.

## Why the downstream metrics barely move

The binned rule assigns each Gauss point to the voxel that contains it and
evaluates that voxel's polynomial there. So the binned stiffness is exactly
Gauss quadrature of the true stiffness integrand on each chart.

For C¹ quadratic splines, the strain products are continuous across voxel
faces, with kinks only. The large per-voxel moment errors come from the
discontinuous voxel indicator, and they largely cancel in the assembled
matrix. This is an explanation consistent with the data, not a proof:

* the extension step is not analysed here;
* the pocket R1 coefficients themselves differ from R2 by 3.6e-3.

The quantities that are per voxel, such as volume fractions for the
extension threshold, are where an exact split would matter. The strong set
equals R1's for every run, except the crossed-cut split q2, split q3 and
ramp q3 runs.

## Limits

* binary64 Bernstein coefficients; bounded floating-point single-voxel
  tests, not certificates.
* Separability is tested on 5³ samples at a tolerance of 1e-9 grid units.
* Python implementation: points and evaluations are the cost measures, and
  wall times are not comparable with the Rust kernel.
* Two cases, one geometry family each. No fresh case was available for the
  post-hoc variants.
* Boundary loads, THB layouts and the Rust moment kernel are unchanged.

## Reproduction

```
PYTHONPATH=scripts:scripts/experiments python3 scripts/experiments/knot_split_compare.py \
  docs/results/tutorial-pocket docs/results/knot-split-quadrature/pocket.json \
  --r2 4:10,8:10 --ramp 3,4,6,8 --cache /tmp/cache/pocket
unzip docs/results/crossed-localization/inputs.zip -d /tmp/crossed
PYTHONPATH=scripts:scripts/experiments python3 scripts/experiments/knot_split_compare.py \
  /tmp/crossed docs/results/knot-split-quadrature/crossed.json --count 21 \
  --r2 2:12,4:10 --ramp 3,4,6,8 --cache /tmp/cache/crossed \
  --solve "R2 current x2 q12,R2 current x4 q10,current q4,current q8,current q16,split q4 depth8,split q4 depth12,split q8 depth12,posthoc ramp q8 depth12"
```

`--cache` stores each moment array, so the expensive references can run in
separate processes with `--only`. The pocket ×8 reference took 54 minutes
on one core.
