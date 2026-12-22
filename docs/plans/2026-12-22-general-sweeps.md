# Claim: regular sections and station solids — frozen protocol

Base `a2f08a99`. The owner-supplied Astra night brief (22 December) sets the
following gates. This file and `tests/references/stations/` freeze inputs and
independent checks **before** kernel changes. No selection using any builder.
Independent checks are numerical falsifiers, not geometric certificates.
No conclusions about all mechanical parts or performance comparisons.

## Draws and gates

Use the first 16 hex digits of the full code-freeze Git object name of each
lot as a big-endian unsigned seed. No seed search. Single reserved invocation
per lot, `--release --locked --offline`, after development tests. Preserve
raw rows and failures. Missing checks, arithmetic failures, exhausted budgets
and indeterminacy are not passes. Never replace a failed draw. Report elapsed
construction median and maximum, charts, nonempty spans and controls on
outputs; report rejection categories and replay keys even on failed gates.
Development: `sections(None)` (owner's 288 exposed cases with pocket depths
flattened), other generators seeded with small constants. Reserved draws are
new **draws**, not a guarantee of unseen equivalence classes in finite families.

1. `sections(Some(seed))`: first 168, at least 152 passes (90%); last 120,
   at least 84 (70%). Four 24-case edge corpora, pockets treated as holes;
   jitter centres independently by up to 7/32 mm on a scaled lattice to
   reduce exact repeats. Twelve draws of six grid densities, fifteen draws
   of four star valences with/without a hole. All outlines enclose the slots;
   grid radii plus offsets < half pitch. Star rays have gaps < 116 degrees
   before rounding at minimum radius 25, hence clear the central radius 11
   even after vertex rounding. All refusals count as limitations. Require
   exact loop/trace coverage, strictly positive orientation and certified
   planar spectral condition <= 50 on closed **local unit spans**. Compare
   the unit sweep against shoelace minus polygon/disk areas and check Gauss
   nodes against independent parity/radius predicates.
2. `profiles(seed)`, 50/50 pairs. Extrude along Z and rotate about Y at
   negative offset (one to four quadrants). Rectangular profiles include
   solid, square and rational round openings. Require agreement with both
   `native_body_rings` and `revolution::revolve` in material coordinates
   (inverse translation/rotation to the same section and range), numerical
   moments and analytic volume (area × height, Guldin), not chart equality.
3. `lofts(seed,false)`, >=45/50 at closed-span 50; also require all ten
   `named_lofts()` (scale, translation, cone frustum, square to disk and disk
   to rectangle, each with and without a hole). The random class changes
   hole sizes independently up to 20%, offsets <= sqrt(18) on pitch 200.
   Report `lofts(seed,true)` separately, no gate. Compare against Simpson's
   formula for quadratic area in physical height. A different homogeneous
   speed must not change the intended boundary correspondence. Check ordering,
   mixed-term reversal, moving boundary simplicity and hole separation.
4. `paths(seed,false)` and `paths(seed,true)`: respectively 50/50 geometric
   successes on possible cases at >=1.25 directional half widths and >=45/50
   certified at 50 for >=2. Equal counts planar/spatial, exact quarter bends
   and straight legs (last length = profile height). Alternating normal signs
   make monotone staircases in two or three axes; all are feasible. Guldin
   with zero centroid offset; check points in the local transported frame.
5. First 20 profiles, lofts and wide paths of the lot seed for each law
   (both extrusion and rotation on each profile). 100%: exact native replay,
   one valid solid/one shell by `compiled_sweep_step.cpp`, volume and centroid
   against native integration, accepted certified edit with unchanged topology
   or byte-identical refusal. No fallback.

## Controls

`oracle.rs`: 12-point tensor Gauss per rational span, independent Bernstein
basis/derivatives on extracted nets. Compare absolute differences to
`2e-7 max(1,abs(reference))` in mm units, numerical QA only. The shape and
motion predicates above distinguish feasible and impossible inputs, not the
kernel's refusal text. For strong lofts check endpoint hole clearances against
rectangular stock and adjacent slots; unknown feasibility is a limitation.
Use interior and just exterior probes at known section positions; require
rotation (at least axis permutations), translation, uniform scaling and
near-miss tests separately before qualification. Record any missing controls.

Counterexamples: touching holes or stock, crossing loop, missing loop,
nonincreasing levels, forced 180° square twist (90° control), radius at
support width (strictly above as control), U-return collision (clear U as
control), nontangent join. No old builder change, no triangulation or host
construction. Two general attempts per obstacle, then record the blocker;
L1 may fall back **explicitly** to pre-certified analysis sections in later
lots, L3 does not block L4, L2 blocks all later work. Results only in
`docs/results/general-sweeps.md` after measurement. Never tune on reserved
results, even when a threshold is missed.
