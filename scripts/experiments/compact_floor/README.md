# Offline check on the public blind slot

Follow the [Rust construction](../../../docs/capabilities/compact-floor-round.md)
to create compact.body.json and compact.step in a fresh directory.
Set the script location from the repository root and run in that directory.
The solve uses Python 3, NumPy, SciPy with BSpline.insert_knot and CVXOPT
with CHOLMOD. The final commands additionally need VTK with rational
Bézier support. Use a separate interpreter for FreeCAD with Part.

```sh
scripts="$PWD/scripts/experiments/compact_floor"
cd "$work"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for level in 0 1 2 3
do
  python3 "$scripts/study.py" "$level" 5
done
python3 "$scripts/export.py" cad new-remote-1-q5 new-side-1-q5 \
  new-remote-2-q5 new-side-2-q5 new-remote-3-q5 new-side-3-q5
```

The optional material audit takes the independent STEP exported from
the rounded SolidCraft design. Run `compare.py compact.step rainure-R1.step`
in the FreeCAD Python environment. For `paths.py`, place high.report.json
and remote-fine.report.json from the earlier 102-chart study in the working
directory. These external files are included in the local review bundle.
The path CSV preserves all one-sided extrema at fixed physical stations.

## Interpretation

This is a numerical diagnostic for one specific R1 model. It assumes the
public history, its coordinate frame, face IDs and partition. Temporary
analysis restrictions and coefficient matching are specific to this
example and must stay outside the production path. Run with assertions
enabled. No fitting of the material boundary takes place.

* Read the Rust NURBS controls and restrict them to 110 windows. Represent
  each restriction in a cubic space by a change of basis at Greville points.
  Use common displacement traces across matched faces. Where linear weights
  differ on straight edges, multiply the same quadratic trace by each local
  weight. Preserve it under further knot insertion. Check sampled basis and
  position agreement on all 210 pairs and reproduction of affine coordinates.
* Use linear isotropic elasticity with E = 70000 MPa and Poisson ratio
  0.33. Pressure of 1 MPa on the positive X face gives a resultant of
  −500 N in X. Fix the negative X face for remote. For side, fix only
  the remaining straight-in-height portion of the left end wall, above
  the fillet. The two cases have different boundary conditions.
* Levels 0 through 2 increase through-thickness and transverse resolution.
  Level 3 starts again from level 1 and adds tangential knots near the ends
  of the fixed wall, continuing those knots along matched strips. It is
  a separate sensitivity check. All levels retain the same design body.
* The corner displacement is the norm at (80, 0, 0) mm. Floor probe values
  are von Mises stresses at (54.2, 25, 4) mm. Keep the limits at (20, 20, 5)
  mm separate. This is the end of an ideal clamp in the side study.
  A peak there has no demonstrated finite mesh-independent value.
* The VTU reader check evaluates one seeded interior station per rational
  cubic Bézier cell, comparing both position and displacement against the
  splines. The CAD file carries zero displacement. No stress values are
  attached. Visualization tessellation and analysis discretization are
  separate from the design volume count.
