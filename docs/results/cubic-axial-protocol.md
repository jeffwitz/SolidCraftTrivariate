# Locked full cubic axial trial against graded FEM

Claim / companion to [the oracle freeze](floor-oracle-protocol.md). No
hierarchical refinement, change to a default, load, geometry, material,
article or original controls. All choices locked before the new FEM
readback. Complete H and A, same 192 / 180 axial faces only. No individual
face selection by results. No tuning on new A or end stresses; commit
trial and scoring code before those fitted comparisons. Original controls,
old geometry and locations are exposed. New panel primary. Old panel is
a regression including all prior failures, not new independent evidence.

* Read #256 order 6 and 4 H0/A0 (original quadratic C⁰), Hb/Ab (matched
  quadratic C⁰) and H1/A1 (quadratic C¹), verified against the archive.
  Preserve their primary L5 comparison. Use the exact same b correction
  for the two new fields, on **all** axial lines, including perimeter.
* `c`: cubic C⁰ control, thirteen independent scalar slots along a line
  through four layers. `s`: cubic C¹, ten slots (both extreme values,
  two Bernstein interior controls per layer; shared endpoints by the
  physical h-weighted formula). No prescribed boundary component changes.
  Same transverse Q2 / triangular P2. On adjacent cells take only the
  cubic-minus-quadratic trace extensions from incident enriched entities;
  never leave unmatched cubic faces. Propagate actual nodal values to the
  vertex-fit stencils. Check continuity for all incident traces and full
  physical gradient of s on all selected joins, not merely point DOFs.
  Demonstrate independent line parameters, affine reproduction and nested
  inclusions b ⊂ c, 1 ⊂ s ⊂ c with analytic, manufactured and actual tests.
* Compare s vs 0 in particular; require within 1% in **whole-solid** free
  components P and U for the near-dimension label. Report per-line and
  total dimensions, raw and scaled estimates and resources as in #256.
  Neither equal wall time nor local dimension equality is inferred.
  Run P and U at q6 and q4 for c and s. Same material, top and base, work,
  free residual, force, numerical and geometry gates as the [prior freeze](axial-floor-fem-protocol.md),
  15 GiB limit, ordering for the three nested pairs under each load/order,
  q4/q6 global variation <0.1%, floor group tensor variation <1% on both
  panels. Read both sides of all faces with order five on the q6 fields,
  displacement gap <1e-9 mm, basis-column C⁰ and selected s gradient
  mismatch <1e-8; require selected s peak traction below 1e-7 MPa. Report
  actual RMS strain, traction, W difference, mean energetic jump,
  sampled peaks and migration. No recovery, filtering or change to THB.
* Primary global and local comparator N1; also retain differences versus
  N0 and L5. Same 1% P energy and U reaction checks vs N1 and L5, same
  exposed opening VM <3%, keep all previous rim diagnostics. Same group
  definition and separate gate per panel/load: N0/N1 tensor spread >5%
  unresolved; otherwise require both tensor and VM ≤10% and neither
  degrades by >2 points vs that layout's 0. Report raw tensor, VM,
  displacement and sampled peak and position shift. Retain the same
  tests with L4/L5 separately. No backfill from the more favourable
  pair. Explicitly compare vs b, 1 and c on each layout. Report whether
  the central layer band in P recovers the missed non-deterioration gate
  (both panels). For a stable directional signal require the sign of a
  difference to agree on N0 and N1; for clear separation additionally
  require its magnitude to exceed the pair spread. For superiority all
  gates must pass, every group be resolved and tensor differences clearly
  smaller for both loads, groups and layouts on both panels. Otherwise
  report the restrictions, including unqualified regions and cost. No
  point-based claim about the physical crease itself.
