# Strong traces on native column parents · offline protocol

Base aadb2dde2f84e41a1bdfb065c99041144a07f97b. Keep its saved bodies,
interface rectangles, orientation and design faces. No fitting a new CAD
partition. Reproduce the 22 histories and their 22 transformed copies with
[the original verifier](../../capabilities/transverse-contours.md).
In that output directory, LC_ALL=C sha256sum *.body.json | sort -k2 | sha256sum
gives 39b649aee70e59b1552254c6b90439cc3bce8170b0eb385824ca5a4394b4863f.
Develop on diameter and even free indices. Reserve chord and odd indices
for an internal repeat after implementation. All shapes and the old FEM
are known. No blind generalization, production or stress qualification.

## Exact gates

- On the actual C0 extruded spans check native trace agreement and test
  raw rational Q2 compatibility (mapped breaks and proportional weights).
  Report failures separately. Do not equate physical coincidence to field
  compatibility.
- Test an explicit second space. Rational Q2 nodal interpolation per element,
  shared piecewise rational Q2 edge values on the union of the two face
  partitions, and local extensions of trace differences into that element.
  Continuous quadratic axial field with an analysis break at the height
  change. No mortar, weak constraint, penalty or propagated tensor split.
  Require exact rational identities on every oriented subface, independent
  trace coefficients up to topological node identifications, consistent
  vertices and affine reproduction. Test one extra local planar bisection,
  report affected support and constraint depth. No remote dependencies.
  Test damaged orientation and weight controls. Reject unsupported cases.
- Replay every body at one subdivision per span and the local perturbation.
  The loaded cases must pass on every solve grid as well.

## Loaded checks

Repeat the load of 6342d235956e0929669ab337ef06b680d5d430ef on diameter
and chord. Clamp x=0, apply 1 MPa towards -z to the residual pad top.
E=210000 MPa, nu=0.3. Use n=2,3,4 subdivisions per planar span and per
height band. Grade axial elements quadratically towards the joint. Integrate
over all trace breaks with 8 planar Gauss points per direction and 4 axial.
Repeat n=4 with 12 planar points. No selection by result.

Reuse the independent cubic STEP FEM at probe size 0.85 mm, only after
checking SolidCraft STEP identity apart from product/file names. Original
STEP SHA-256 for diameter and chord, respectively:

- 231574c9cc293fa53edc828f6f594ad7cc55c720c6fe332b9b66ea9a83d38501
- 23b9b0799dac5c8eabfe320fd784721bfe4711bf521c0b2c950c3f0ea12d1667

Frozen FEM outputs in the same order:

- d50eb72e585c33f0b2182c7e2e66d0e579b731de531a571aa05cb1bf0d630c09
- 75679483bf403e8408bd6b3c4ac8b01210b7cf77f271c6819681c6d483590ffd

Check all six rigid modes and nine affine energies (1e-8), volume,
loaded area, wrench, reactions and free residual (relative 1e-6).
Require <=1% final work change, <=0.1% quadrature change, <=2% final
work and displacement errors and <=10% tensor and von Mises errors on
each of the five original groups (6,6,6,6,8 probes, relative aggregate
Euclidean norms). Compare n=4 at order 8 with the FEM and report the
earlier partition's work for context. Leave every missed gate visible.
Trace validity and mechanical accuracy receive separate verdicts.
