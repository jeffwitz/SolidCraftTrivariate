# Claim · Loaded concave rails on an oblique step and a blind pocket

See the [smooth cubic comparison](cubic.md) for all four load cases.

See the [nonmatching rail and free-end comparison](transfer.md).

See the [subsequent spacing replay](spacing.md) for a separate protocol and boss transfer.

Finite study on two synthetic solids. See the [frozen protocol](protocol.md)
at `724a4252b` and the [supplementary load](nonuniform.md) at `27484a047`.
The baseline is `4b4e33d03`. Neither the geometry fixtures nor the Python
solver implement a production route. The earlier annular boss is separate
development evidence. The decision thresholds are unchanged.

## Measurements

These values are percentages. The peak column compares absolute tensor
maxima. The local column is the worst absolute component difference divided
by the largest absolute reference component on the sample set. VM and signed
tangent have their own denominators. Displacement uses a vector norm.

| Fine IGA solve | Energy | Displacement | Peak | Local | VM pointwise | Tangent pointwise |
|---|---:|---:|---:|---:|---:|---:|
| Oblique step, constant pressure | 0.0208 | 0.0800 | 0.00091 | 4.658 | 0.995 | 0.576 |
| Blind pocket, constant rim pressure | 0.0235 | 0.0616 | 0.00041 | 4.488 | 0.794 | 0.585 |
| Oblique step, variable pressure | 0.0213 | 0.0830 | 0.03603 | 4.639 | 0.959 | 0.613 |

| Max component error | 12 | 24 | 36 | Jump at contact, 12 → 24 → 36 |
|---|---:|---:|---:|---|
| Step | 12.80 | 6.07 | 4.66 | 3.08 → 1.94 → 1.37 |
| Pocket | 12.78 | 5.97 | 4.49 | 3.36 → 2.04 → 1.43 |
| Variable | 12.78 | 6.05 | 4.64 | 3.08 → 1.93 → 1.36 |

All fine samples meet the numeric limits. Both preceding levels fail in
each case. The largest error occurs on the fillet side of the shared wall,
0.02469136 mm below contact. On the variable load it occurs at y=0,
the more heavily loaded end. There the shear is +0.09238 MPa in IGA
and +0.01861 MPa in FEM. On the pocket it is −0.08460 against −0.01739 MPa.
A 5% threshold relative to the tensor peak can admit large relative errors
on a weak component. On the middle level even its sign can be wrong.

The [complete table](summary.csv) includes quadrature controls, the first
five degrees, both ends or symmetry planes and the condition estimate.
At the first level, raising Gauss order from 6 to 9 changes the local
percentage by less than 0.001 point. Only this quadrature check was run.
The fine step uses 270350 free unknowns on 10704 cells, the pocket 274030
on 10888 cells per reflected quarter. Seven power and inverse iterations
on the diagonally scaled operator give estimates of 3.43e5 and 3.66e5.
These are estimates, not certified upper bounds. The measured equilibrium
residuals in force and moment are below 1e-8 N and 1e-7 N mm.

## Checks and boundaries of the result

- The constructor in geometry.py creates synthetic nets with unchanged
  parent identities before and after the edit. The lower column reaches
  z=7 instead of 5 on the common wall. The automatic cut y=5+0.35(x−10)
  remains oblique through the loaded step. Rational projection along y
  makes that planar cut possible for a straight rail. This example does
  not generalize to arbitrary oblique cuts of a torus.
- The Rust wide reader validates round trips and orientation. The step
  has 4 parents, 14 spans and 11 interface comparison cells. The pocket
  has 12 parents, 64 spans and 68 comparison cells. FreeCAD constructs
  both independent rolling fillets on primitives. Each exported STEP gives
  one valid solid and zero measured excess and deficit. The reference
  volumes are 858.58407346 and 5942.01206530 cubic mm. No host history
  translation or automatic fillet selection is exercised.
- regular.py checks positive homogeneous weights and the exact Bernstein
  determinant. Only the two step rail segments and eight pocket rail
  segments vanish. The coefficients immediately adjacent to each zero
  row are positive, so the determinant has first order in the sum of
  distances to the two contact faces. The map is regular elsewhere.
  For these fixtures the transverse direction increases strictly across
  the strip at each fixed height by the determinant sign and positive
  height derivative. Its ends are the riser and the floor or fillet.
  The step partition is a strictly ordered affine interpolation between
  the ends and the cut. In the pocket the sector direction is monotone
  on the circular strip. The inner transition joins the central square
  to the circle with simple boundary and positive determinant, giving
  one preimage in the planar interior by degree. Adjacent sectors tile
  by reflection. These arguments are specific to the two maps.
- traces.py checks the rational transverse profile on all longitudinal
  controls and the matched parent faces. The common rational weights on
  shared traces give identical trace spaces after the same restrictions.
  The implementation also checks every internal Q2 face numerically with
  shared coefficient indices, including 28988 and 29536 fine pairs.
  The two contact equations use exact rational jets and independent pivots.
  They preserve affine fields. The local argument in the
  [stress decision](../../decisions/2026-12-26-concave-fillet-stress.md)
  gives bounded gradients and hence integrable stiffness on the constrained
  strip. limits.py independently computes the gradient from each of the
  two differentiated equations without inverting the singular Jacobian.
  At the sampled stations the difference is below 2e-8 percent of the
  common scale. Jumps between incident volumes decrease but remain nonzero.
  No neighbour gradient condition, mortar or Nitsche term was used.
- The step with constant pressure has a plane-strain solution and is
  diagnostic. The variable load is genuinely 3D. A separate T6 Fourier
  reference uses three displacement amplitudes and orthogonality of modes.
  The pocket uses a T6 axisymmetric reference with hoop strain. The finest
  pair differs by less than 0.33% of each stress scale and 0.006% on global
  quantities. The FEM geometry is built from the section, independently
  of the IGA nets. The comparison uses raw triangle values at common
  positions, selecting one containing triangle. No averaging or exclusion
  band. A sample maximum does not bound the continuous supremum.
- The results do not prove accuracy on general parts, detached fillet
  ends, crossing fillets or discontinuous loads. Porting the full map,
  contact equations and automatic mesh selection to Rust and reproducing
  these controls remain separate work. No product admission or switch.

## Replay

Run in a disposable copy. The scripts use Python 3.12, NumPy 2.4.4,
SciPy 1.17.1, CVXOPT 1.3.3 with CHOLMOD, Gmsh 5.0.0, matplotlib 3.10.9,
SymPy and FreeCAD Python. Keep assertions on. Slot inputs are the three
previous public control bodies. slot_field.py adapts the manufactured
displacement and point evaluation supplied with the slot review.

In a checkout, set FC to the FreeCAD Python executable and P to the
scientific interpreter. SYM can point at a separate SymPy interpreter.
Run the scripts from this directory. The working tree must be writable.

    bash cad.sh
    bash replay.sh

The separate review ZIP includes the CAD and solutions. Verify its
manifest before changing files. Running cad.sh again changes STEP header
timestamps. Recompute solution source hashes by replaying the solves.

    sha256sum -c SHA256SUMS
    python3 check.py
    python3 probe.py vary 12-6 12-9 24-6 36-6
    python3 limits.py vary-36-6
    python3 plot.py

check.py audits saved results. probe.py samples saved fields again.
replay.sh runs the non-affine control, negative controls, mesh audit,
independent references and all 12 loaded solves. The ZIP also includes
the decision text and patches for the baseline.
