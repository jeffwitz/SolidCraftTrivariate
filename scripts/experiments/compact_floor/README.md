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

## Correction to the side-clamp comparison, 28 December

The 0.25 mm Tet10 result was a coarse comparison point. The review supplied
the following wall-seed sequence for the same clamp and pressure. Values
are strain energy (half work) and displacement norm at the original corner.

| Method | Unknowns | N mm | mm |
|---|---:|---:|---:|
| Tet10, 0.25 mm | 183390 | 0.451830 | 0.00632066 |
| Tet10, 0.125 mm | 236589 | 0.453975 | 0.00644877 |
| Tet10, 0.0625 mm | 311790 | 0.455071 | 0.00651365 |
| Python level 3, 110 analysis windows | 54048 | 0.452964 | 0.00640957 |
| Rust parent field, depth 3, 12 mm | 38664 | 0.453941 | 0.00646083 |

Relative to the last Tet10 row, Python level 3 is lower by 0.46% in energy
and 1.60% in displacement. The earlier +1.35% displacement comparison
used the 0.25 mm row (and rounded outputs). Neither sequence establishes
convergence. The two IGA rows use different spaces. The reduction from
102 to 24 design parents describes CAD compactness. In the Python replay,
the improvement came from inserting tangential knots at the ends of the
restraint. No peak stress at a fixed/free transition is qualified here.
