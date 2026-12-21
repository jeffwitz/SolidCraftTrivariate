Solve a compact pocket with a fillet
======================================

This is a **polynomial fitted control**, not the compiled straight sweep,
the wide-integer :doc:`shared crossing <shared-study>` or an immersed grid.
Compare the *mechanical* partition with the saved parents. For the linked
variant and its different load case see :doc:`pocket-study`.

You will replay a saved native feature, load its top face and inspect
the difference between design volumes and analysis cells. Start in a
clean checkout with Cargo, Python 3 and unzip. The initial fetch needs
network access. Rust performs the solve without SciPy. Allow a new
output directory for every run.

.. figure:: ../_static/atlas/study.svg
   :class: atlas
   :alt: A section cuts the actual pocket through its axis, with a larger detail at the left lip.

   The S5.6 stock is 10 × 10 × 8 mm. The pocket is 2.5 mm deep and the fillet radius is 0.125 mm. The central detail enlarges the arc. Arrows show the x–z projection of the traction, omitting its y component.

Prepare the pocket
------------------

.. code-block:: sh

   cargo fetch --locked
   cargo build --locked --offline --profile iter --example solve_polynomial_native
   out=build/pocket-lesson
   mkdir -p "$out"
   unzip -o docs/reviews/s56-singular-rust/reception.zip fillet/feature.json job-q16.json -d "$out"

Open ``job-q16.json`` in the lesson directory. Identify the material
(74,500 MPa and Poisson ratio 0.27), lower clamp and top traction.
The feature file contains the construction history. The archive also
contains old results, which we deliberately left out of the extraction.

Solve and inspect
-----------------

Run this in the same shell. The field option matters because the
default driver uses a different approximation.

.. code-block:: sh

   python3 scripts/solve_native.py --engine rust --field certified-polynomial-q2-c0 \
     --rust-polynomial target/iter/examples/solve_polynomial_native \
     --model "$out/fillet/feature.json" --job "$out/job-q16.json" \
     --quadrature auto --output "$out/auto"
   python3 - <<'PY'
   import json
   with open("build/pocket-lesson/auto/result.json") as stream:
       result = json.load(stream)
   for key in ("parents", "cells", "scalar_dofs", "free_dofs", "q",
               "strain_energy_n_mm", "relative_residual"):
       print(key, result[key])
   PY

Expect 5 parents, 13 cells, 171 scalar coefficients and 438 free
displacement coefficients. Three components give 513 coefficients
before the clamp removes 75. At q16 the strain energy should be near
0.03451225 N·mm and the relative residual small (about 7 × 10⁻¹³
in the recorded run). A small residual checks the discrete equations.

.. container:: study-pair

   .. figure:: ../_static/atlas/magnitude.png
      :alt: Displacement grows from the clamped base to the top of the cut pocket.

      **Displacement magnitude** · 0 to 0.00064 mm

   .. figure:: ../_static/atlas/von_mises_mpa.png
      :alt: One-sided cell stresses near the lip and floor of the pocket.

      **Von Mises stress** · 0 to 5.5 MPa

.. container:: study-note

   Rust q16, S5.6 archive. The plane y = 5 mm reveals the pocket floor
   on the undeformed grid. Color runs from dark green to orange over
   0–0.00064 mm and 0–5.5 MPa respectively. The left view interpolates
   point magnitudes. The right view preserves each display cell's stress.
   The grid shows visualization subdivisions, not displacement unknowns.

Inspect the input again. The five design volumes are still there.
The 13 cells belong to the derived analysis. To see why further
integration subdivisions do not add unknowns, read
:doc:`../explanation/singular-maps`. If the run failed, use
:doc:`../how-to/diagnose-singular`.
