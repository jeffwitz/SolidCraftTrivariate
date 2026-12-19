# Claim freeze — fitted through-turn refinement

On 68f9a604 before solves. Independent plane stress test, **not** a new
crossing solve. Confocal annulus z=c(t+m/t), |t|=1..2, c=(a+b)/2,
m=(a-b)/(a+b), b=1. Development aspect ratios a/b=1,2,4. Held out 8,
run only after development code commit. No tuning to scores. E=70000,
nu=0.33, far field unit tension in y. Traction-free hole. Project exact
Inglis outer displacement once onto the coarse periodic trace (physical
L2, order 16); keep it fixed. Independent complex potentials in tests;
check free wall traction, far field and both exact tip stresses 1+2a/b.

Four rational quarters t/|t|=i^k(1+i s)/(1-i s),
s=3u/4+5u^3/8-3u^4/4+3u^5/8. Periodic angular Q2 C1 cardinal THB,
initial 32 angular x 6 radial. Levels 1..4 dyadic, mark inside previous
mask, first three parent radial rows. From third step require local wall
curvature times wall tangent cell length >0.12 at angular midpoint; include
one angular neighbor each side. If empty repeat space. Compare through-turn
with blocked marking: exclude one original angular interval either side of
both major-axis tips throughout, otherwise identical (not equal DOF; both
have continuous coarse fields). No stress input. Check unity, dyadic
transfer <=1e-10, finite solves, residual relative to imposed forcing
<1e-8, max wall seam stress discrepancy <=1e-6. Gauss 6/9 per live cell;
high order primary. Require relative change of both tip stresses <0.2%.

Report free components, raw yy stress at both tips and max relative error,
wall tensor relative L2 (Frobenius, 4096 uniform parameter stations weighted
by arc speed), max sampled wall hoop stress and distance from nearest tip.
Require through-turn final tip and profile errors <=5%, both below initial
and blocked final, and peak distance <=0.05 b (location not scored for
circle). Retain failures. No general convergence, cost, 3D or partition
superiority claim.

Separate feasibility diagnostic on the known retiled crossing feature.json
SHA256 ae8c9096b4f23227338fba62a585531ac37d6104c598a86970a08cb47d8be1f9.
Inspect the side opening in the straight entry section (Y=-20). CAD nets
and previous scores known. Test exact one-sided tangent compatibility at
the two projected extremal joins and local translated layers into material;
no smoothing, no FEM input. Require exact aligned positive tangent rays for
a regular smooth chart following the recorded wall. Distinguish field jet
transmission from chart smoothness. No host/body or service qualification.
