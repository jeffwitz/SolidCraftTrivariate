# Capability: Native mechanical result display

The SolidCraft companion can display a completed, identified polynomial Q2/C0 displacement study. The input is the immutable native feature used by Rust or the exact regular analysis body and its patch map produced for the external engine. The exporter consumes the computed coefficients. The current native document and its NURBS controls are never edited for display.

Rust and MFEM give cell-local values on the 27 quadratic Lagrange nodes. The G+Smo adapter evaluates the exported C0 Bernstein coefficients at those same nodes on each span. Positions use the original homogeneous B-spline maps. A display cell contains six subdivisions per axis. The VTU stores the displacement in mm and its magnitude at vertices, and the physical strain tensor, Cauchy stress tensor in MPa and von Mises stress in MPa at the interior centers of display elements. Each analysis cell owns all its visual points, including its interface points. This preserves one-sided stresses across C0 interfaces. The energy in N·mm and the total support reaction in N are available as VTU field data.

Stress evaluation requires a positive Jacobian at the strictly interior sample. The mechanical solver establishes admission of the map and approximation space. The sampled visualization does not certify geometric validity, local stress error or behavior on a singular rail.

**Open results.** Choose the displacement magnitude or von Mises stress and an amplification in SolidCraft. Zero shows the initial shape. One shows the physical displacement. Larger factors magnify the displacement while keeping the physical field values. F3D opens the colored field directly. The ParaView fallback opens the VTU for interactive postprocessing. Opening a magnified view writes a derived file beside the solution and preserves the original VTU.

**Dependencies.** Display export uses NumPy, SciPy and VTK's Python bindings. Display uses F3D or ParaView. These are companion-side dependencies. The Rust mechanics CLI does not import these packages. Unknown fields, invalid magnifications, incompatible polynomial lattices, invalid interior samples and missing display applications fail explicitly.

**Verification.** Run `python3 tests/test_native_result_view.py` for fifty seeded affine maps and analytical stresses under axis permutations, scale and translation, plus invalid view controls and a boundary-stress refusal. The desktop reception in `docs/reviews/s57-simulation/` additionally exercises the native filleted blind pocket and a regular through-cut part.
