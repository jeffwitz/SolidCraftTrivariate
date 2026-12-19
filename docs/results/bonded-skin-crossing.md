# Bonded spline opening skins under uniform Dirichlet travel

[Freeze](bonded-skin-crossing-protocol.md) · [Scripts and replay](../../scripts/experiments/bonded_skin_crossing/README.md) · [Scores](bonded-skin-crossing/metrics.json) · [Raw tensor archive](bonded-skin-crossing/stresses.npz) · [Mesh hashes](bonded-skin-crossing/meshes.sha256)

Claim, `97745200`, frozen at `63af2f87`. One known part. Research only.
This is the **uniform U condition**, not mean control or pressure. Bottom
fully clamped, entire flat top of both phases prescribed uz = −1.235415760
µm (code uses −0.001235415760227482 mm), X/Y free, remaining surfaces free,
no unilateral contact or applied loads. Synthetic E=2000 MPa skin and 500
MPa core, nu=0.30. Neither the old homogeneous nor the pressure tensors
are an oracle here. Same old probe coordinates, not used to solve.

## Shared interface, different discretizations

The two outward sketch offsets interpolate 129 normal samples per original
arc with one shared endpoint normal per join. Their same cubic B-spline
knots and poles drive OCC and spline integration. Extrude through the
stock and to the blind depth + 0.75 mm respectively. Take their union
intersected with the remaining material. The nominal 0.75 mm is not an
exact 3D distance at the floor, bevel, small tangent defects or intersection.
No external stock skin. No geometric certification or calibrated FFF law.

* FEM: verified opening-bevel STEP including bevel and round. The initial
  coarse attempt with separate overlapping cutters failed HXT (segment
  through a facet). Fuse the two tools **before** fragmentation, refine the
  through tips and crossing zone in the size callback; no score available
  at that point. One shared mesh, conforming quadratic H1 in both phases.
  Coarse/fine lateral target 0.50/0.35 mm and remote 4.5/3.6 mm. Gmsh
  warned about edge parametrization and initial distorted quadratic cells.
  Apply the existing Jacobian Bernstein ratio screen and retract 104/107
  midside nodes before use. This can locally perturb a boundary. Use the
  mesh integrals, not the low-accuracy OCC mass diagnostic. Free counts
  717584/1031226; 9316/9633 prescribed vertical top coefficients. All 8896
  positions located, material verified at each, 4448 in each phase.
* Splines: direct sketch CSG, same previous masks, no old displacement.
  Integrate the whole solid at skin stiffness minus the excess stiffness
  in the core (enlarged cutters remove the entrance bevel from that domain).
  Top trace prescribed on 630 vertical coefficients. Q2 bulk alone vs same
  plus two lateral sleeves. Use sketch-to-offset rays up to twice their
  length, common angular and depth controls as the earlier trial, radial
  cubic triple knot at 0.75 mm; five active radial functions. Weight both
  cross and self work by phase. Bounded by ports, authored join, entrance
  bevel end and safe depth on each branch. The other interfaces, including
  the intersection and through-only walls, retain a C1 bulk field. Not a
  complete material-fitted atlas. At q9 volume 166926.145 mm³, loaded area
  3066.947 mm², skin 5054.278 mm³; fine FEM 166925.952, 3066.953, 5054.425.
  The two meshes and the CSG do not have pointwise identical boundaries.

## Interface check

One common normal at the bond, one-sided strains using the correct material
on each side. Compare the traction vector gap, not the full stress tensor.
Area-weighted RMS gap divided by RMS of the arithmetic mean traction, 3584
left and 7168 right samples per solve. C1 alone has ratio 2(4−1)/(4+1) =
120% identically for nonzero tractions. Hybrid q9 left/right 62.33/61.63%,
q6 62.29/61.67%: **all fail 5%**. The common bulk cancels in the displacement
gap; maximum <3e−20 mm. Absolute q9 hybrid RMS gaps 9.35/7.71 kPa; maxima
41.36/41.33 kPa. The peak gaps did not improve over bulk (40.51/39.50 kPa).
This checks only the two sleeves, not all material interfaces.

![Two sleeve interfaces](bonded-skin-crossing/bond.png)

Post-score breakdown: one angular knot span near either port or authored
join, or one depth span near either end, covers 38.3/25.7% of the sleeve
areas but 89.8/86.3% of the squared traction gap integral. Outside that
union the ratios remain 26.7/28.8%. This does not isolate a cause and no
sample was dropped from the decision.

## Paired mechanical and local comparison

**Neither spline field passes.** The independent reference passes the frozen
stability screen, not a proof of convergence. Mean versus uniform travel
is not being compared: both FEM meshes and all spline solves have the
same pointwise vertical trace. Energy error equals reaction error since
2U=dR. All free residuals and net and base-only imbalances pass. Relative
top RMS for each FEM <7e−16; all prescribed spline coefficients equal d.
Tetrahedra: coarse 162429, fine 235777. Changes relative to the fine FEM:
0.035% half-work, at most 3.991% VM lines. The latter is not negligible
compared with a 5% gate. q6 to q9 changes below 0.00027% energy and 0.124%
VM for either spline arm. A and B are the original y=−19.4705 and −14 mm
sections. All line errors are relative discrete L2 of unsmoothed von Mises.

| Field | Free | Downward N | Half-work N mm | Error % | Skin A / B % | Core A / B % |
|---|---:|---:|---:|---:|---:|---:|
| FEM fine | 1031226 | 34.00274 | 0.02100376 | ref | ref | ref |
| FEM coarse | 717584 | 34.01456 | 0.02101106 | 0.035 | 3.991 / 3.737 | 1.904 / 1.799 |
| Bulk q6 | 39855 | 34.70231 | 0.02143589 | 2.057 | 18.388 / 18.418 | 29.093 / 30.094 |
| Bulk q9 | 39855 | 34.70236 | 0.02143592 | 2.058 | 18.384 / 18.414 | 29.092 / 30.093 |
| Hybrid q6 | 48405 | 34.58015 | 0.02136043 | 1.698 | 5.798 / 5.399 | 8.731 / 9.215 |
| Hybrid q9 | 48405 | 34.58024 | 0.02136049 | 1.698 | 5.797 / 5.406 | 8.746 / 9.229 |

![Raw profiles by material and station depth](bonded-skin-crossing/profiles.png)

| q9 | Fine FEM / hybrid peak kPa | Error % | Motion mm | Side FEM / hybrid |
|---|---:|---:|---:|---|
| A 0.5 | 67.074 / 68.978 | 2.839 | 0.743 | left / left |
| B 0.5 | 64.375 / 67.731 | 5.212 | 0.045 | left / left |
| A 1 | 29.977 / 29.324 | 2.179 | 42.073 | right / left |
| B 1 | 29.993 / 29.578 | 1.381 | 42.073 | right / left |

Both meshes agree on the end reversal. Both hybrid primary locations pass
0.75 mm, but B amplitude fails and all four line errors exceed 5%. Core
locations diagnostic only. Both bulk primary locations fail. Post-score
inside/outside split (804/1420 stations per line): the q9 core A/B errors
inside the sleeves change from 29.73/31.00% to 8.00/8.64%, but outside
**increase** from 16.11/14.60% to 16.47/14.77%. These subset norms have
separate denominators. No claim beyond these stations; no equal-cost trial.
Four test checks include affine work, bond and gradient samples, original
Dirichlet target and raw principal-stress readback of 20 comparisons.
[Blocker and options](../blockers/2026-12-19-bonded-skin-crossing.md).
