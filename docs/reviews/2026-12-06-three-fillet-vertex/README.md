# Three equal fillets at a vertex: reviewer material (2026-12-06)

Provenance: independent mathematical review relayed by the owner on
2026-12-06 (archive `solidcraft_three_fillets_math.zip`), copied unchanged.

- `three_equal_fillets_math_and_spec.md`: torus-to-sphere limit, exact
  rational sphere-octant volume of degrees (1, 2, 2) with 18 controls, its
  Jacobian `4 r^3 lambda^2 (1 - t^2) / ((1 + s^2)(1 + t^2)^2)`, tangency to
  the three cylinders, whole-cube volume oracle, lots C0-C3.
- `verify_spherical_corner.py`: SymPy oracle (no project code imported).
  Run: `python3 -I verify_spherical_corner.py` (all assertions pass;
  cube 20 mm, R = a = 2 mm, whole top contour: 82.200612200851 mm3).
