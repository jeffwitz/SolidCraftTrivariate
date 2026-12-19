# Claim freeze: matched local Cartesian carriers on native U

Before constructing or measuring the new control. Use `ee959e6a` and the
[native freeze](native-offset-thb-protocol.md), known geometry, archived
bulkY and offsetY, same q6 and q9 bulk matrices and masks (reuse allowed),
unchanged clamp/normal platen, solver, screen and material. Same independent
STEP FEM Uref; hold all four raw lines out of construction and solve, B as
second readout, not a blind shape. No pressure or new FEM. No tuning.

Replace only the XZ carriers in each of the two bands. Split each at its
central zero seam. On each half use the sum of its 60 original XZ functions
as a common window. Multiply by a partition of unity built from isotropic
cardinal tensor cubics in physical design X,Z. Same artificial edges, native
cut rule, same 6 or 13 cubic depth functions. Thus the same total additive
envelope, not identical individual supports or polynomial degree after
windowing. This control still needs the charts; not a new Cartesian THB level.

For each half set pitch sqrt(section area/60), area by 4-point tensor Gauss
per uncut guide span, lattice anchored at design-frame zero. Keep the 60
centres with largest integrated unwindowed basis mass on that half (same
rule, lexicographic ties). Aggregate all other translates into the nearest
retained centre (lexicographic ties). No probe or stress in this choice.
Use full product rule for derivatives. Same quadrature as offsetY for all
blocks. Require summed values and physical derivatives match the original
within 1e-9 absolute on integration stations, positive scaled section mass
(min eigenvalue >1e-10), 88307 free after constraints, scaled SPD solve.
Refuse rather than drop functions or change pitch. No cost or transfer claim.

Require the [original mechanical gates](offset-thb-dirichlet-protocol.md)
including seams and sensitivity for both enriched arms. Compare raw VM
relative line errors at 0.5 mm on A and B at **both** orders. Call a local
win only if strictly lower on all four and both arms qualify. Report reaction
separately; require also no larger absolute relative reaction error at either
order for a joint win. Report both 1 mm lines, tensor norms, end locations,
changes vs bare and failures. Not a causal isolation of orientation alone,
not a benchmark or a test of the reaction plateau mechanism.

## Post-review diagnostic freeze (after the original scores)

Freeze before computing distances, local contributions or reference margins
on `27ea19ad`. Retain the same raw archives, all four Uref sampled maxima
(from principal stresses, no interpolation), A then B as replication, no
new independent geometry. Locations and original scores are already known.
No retuning or change of the original gates.

1. Is any Uref maximum forced to zero **additive** correction by the middle
   join? For each line locate the peak in its original chart by inversion,
   check forward residual <1e-9 mm and compare with the seam u=1/2 over the
   full stored radial guide including the extension. Bound XZ separation
   independently with Bernstein boxes from the stored nets, not a station
   nearest-neighbour test. Report chart u,r, angular and full scalar summed
   window including depth, and largest physical basis gradient. A positive
   lower distance and nonzero window and gradient exclude this direct
   explanation; otherwise investigate, do not infer fatigue qualification.
2. Compare raw squared VM discrepancies within a closed physical 0.5 mm
   ball about each sampled FEM maximum vs the remaining stations at both
   orders. Report the signed reduction inside and outside vs bare, and
   offset vs Cartesian, as fractions of the comparator's whole-line SSE.
   No smoothing or selection of a favourable radius after scoring.
3. For each of the four lines at both orders compute the least unconstrained
   relative L2 change to the vector of reference VM values needed for a tie
   between the enriched spaces. Use the perpendicular bisector in station
   space and check the tie directly. No estimate or bound on actual FEM
   error; neither independent station errors nor a realizable perturbation
   of an elasticity problem are assumed.

### Second mesh addendum, before any L4 platen run

Use the existing L4 mesh and `probes.npz` with the pinned opening-bevel-fit
SHA256s. Change only P5 to P4 in the U FEM driver, preserving travel from
P5, clamp, free tangent, top selector, constitutive law, local elevation
and full 8,896-point location checks. Require residual, trace, balance below
1e-8. Score the same six frozen fields against L4 without refitting. Report
reaction, mesh-to-mesh VM shifts relative to L5 and each line's VM and tensor
errors vs L4 at q6/q9. Ranking robust to this mesh change only if offsets
beat Cartesian on A/B half-mm VM at **both** orders with each reference.
Check the bisector prediction by projecting the observed mesh shift. L4 is
coarser, not extrapolated truth. No error bound, continuum or cost claim.
