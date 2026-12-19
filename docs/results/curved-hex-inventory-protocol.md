# Claim freeze — local curved hex inventory, not a meshing success rate

Baseline `ee959e6a`. No solve. Use [the archived companions](opening-bevel-fit/inputs.sha256)
from [inputs.zip](opening-bevel-fit/inputs.zip), verifying SHA-256. Primary:
`feature.json` (both spline removals, outer fillet and complete opening bevel).
Reserve `before.json` for a second replay after committing the implementation;
these are related known geometries, **not** independent design validation.
Use `job.json` only for the existing cell budget. No adaptive choice from
stresses, trials, timing or the reserved counts. No product tolerance.

## Question and rules fixed before recording results

For each certified analysis restriction, can the existing map meet an
illustrative isotropic condition target **κ₂ ≤ 50 everywhere** on the closed
unit cube, either unchanged or by uniform per-axis subdivision? This round
number above the earlier oblique-pair bound of 41 is for triage only. Repeat
counts at 20 and 100. Use exact rational inequalities; candidate subdivision
counts n_i in {1,2,4,8,16}, product ≤64, ordered by product then lexicographic
order. These are local proposals, NOT compatible mesh counts. Preserve parent,
source domain, exact child bounds, map class, adjacency and physical boundary
lineage. No stored edit. Separate:

1. Nonregular native maps: exclude from this strict route, not from all IGA;
   if the source is wider than the restriction, require incident singularity
   evidence or leave indeterminate.
2. Regular: sufficient whole-box upper bound via a constant inverse
   preconditioner and rational derivative hull. For child scaling D=diag(1/n),
   bound κ₂(JD) by κ_F(AD)(1+e)/(1−e), e ≥ sup ||D⁻¹(A⁻¹J−I)D||₂ < 1,
   A an invertible representative. Report unchanged or first proven split.
3. Where exact corner witnesses rule out **every** candidate, flag map repair
   (not proof that topology must change). In particular ||J_i||₂ ||row_i(J⁻¹)||₂
   is invariant under diagonal rescaling. Everything else stays indeterminate.
4. Check corresponding tangential subdivision counts across proposed paired
   faces. Count conflicts, unresolved neighbours and face-connected groups
   needing work. Never count an isolated success as a conforming mesh.

## Gates

Replay native audit and original classes (primary 115 parents, 990 spans,
890 regular, 96 simple-edge and 4 sector, 2190 paired faces). Every cell once,
every side accounted for. Independent numerical check: SciPy native parent
spline derivatives on a 5³ grid including corners vs extracted Bézier maps
(on the correct restriction), relative to maximum local Jacobian norm, error
≤1e−8; no numerical violation of proven condition caps (relative slack 1e−7).
Compare the worst Q2 and rational q8 historical one-sided condition witnesses
from [distortion.json](opening-bevel-fit/distortion.json) on the same 4×4 face
Gauss rules, relative tolerance 1e−5; use only for verification. Check analytical
boxes and skew maps. Keep failures; one failed gate prevents a passing verdict.
No claim on coverage of unseen parts, geometry change, global injectivity,
field accuracy, physical sizes, solve admissibility or advantage over THB.
