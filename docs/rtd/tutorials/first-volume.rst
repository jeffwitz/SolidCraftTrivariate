One plate, one volume, one load
================================

Make a plate with a through hole. Write its skin for a CAD viewer, then
compute a displacement field **without reading that skin back**. Finally,
check the solver's reaction with a pencil. No desktop, plugin or proprietary
solver is needed. This is the opt-in **compiled sweep** path.

1. Predict the force
--------------------

Open ``tests/references/embedded_perforated_plate.recipe.json``. Find the
40 × 40 mm square, the 12 mm extrusion and the bore from 0 to 12 mm. Its
radius is 5 mm. The three entries in a planar control are weighted x,
weighted y and weight. Divide by the last entry before measuring positions.

We fix the bottom and push down with 1 MPa on the flat top. Since 1 MPa
is 1 N/mm², the upward reaction should be 40² − π × 5², about **1,521.46 N**.
Loading the missing disk as well would give 1,600 N. This is a useful way to
catch a plausible-looking but incorrect face selection.

2. Compile the design once
---------------------------

Use Bash in a fresh checkout, a recent stable Rust toolchain and Python
3.11+ with venv. Run all blocks in the same shell from the repository root.
The first build downloads dependencies. Keep the default Cargo target directory.

.. code-block:: bash

   python3 -m venv build/plate-env
   source build/plate-env/bin/activate
   python -m pip install numpy scipy gmpy2
   cargo build --locked --release --example compiled_sweep \
     --example physical-grid-cells --example solve_polynomial_native

Use a new directory so a failed run cannot overwrite the only copy of a
model. Stop on any error. The job filename refers to a different exercise;
we borrow its job settings, boundary conditions and material, not its solid.

.. code-block:: bash

   d=build/plate-lesson
   mkdir "$d"
   tool=target/release/examples/compiled_sweep
   cp docs/results/tutorial-pocket/job.json "$d/job.json"
   "$tool" compile plate < tests/references/embedded_perforated_plate.recipe.json \
     > "$d/feature.json"
   "$tool" step < "$d/feature.json" > "$d/plate.step"
   python - "$d" <<'PY'
   import json, pathlib, sys
   d = pathlib.Path(sys.argv[1])
   body = json.loads((d/'feature.json').read_bytes())['body']
   print('Volume parents:', len(body['parents']))
   assert len(body['parents']) == 16
   PY

Count **16 parents**. A parent is a volume map with its own control lattice
and knots. Inspect ``plate.step`` if you have a viewer. The interior
partition need not be visible on that surface. Keep ``feature.json``.

3. Ask the solver for the fitted field
---------------------------------------

Read ``job.json``. The support fixes all three translations on ``start``;
the vector on ``end`` is (0, 0, −1) MPa. We require the certified path
explicitly so that a different method cannot mask a failed exercise.

.. code-block:: bash

   python scripts/solve_native.py --engine rust --preparation recipe \
     --model "$d/feature.json" --job "$d/job.json" --output "$d/field"
   python - "$d/field/result.json" <<'PY'
   import json, math, sys
   with open(sys.argv[1]) as f:
       r = json.load(f)
   print(r['field_basis'], r['native_sweep_spans'], r['free_dofs'])
   print('Reaction [N]:', r['reaction_force_n'], 'Residual:', r['relative_residual'])
   assert r['field_basis'] == 'recipe_rational_axial_c1'
   assert r['native_sweep_spans'] == 64 and 'recipe_columns' not in r
   assert math.isclose(r['reaction_force_n'][2], 40**2 - math.pi*5**2, rel_tol=1e-6)
   PY

Why **64 spans** now? Each parent has four knot intervals along the
extrusion. The solver integrates restrictions of those same 16 volumes.
It did not create 64 new CAD features. The displacement field can share
physical slopes on compatible axial joins; a parent boundary does not by
itself promise that continuity.

.. figure:: ../reference/images/through-plate.png
   :class: plate
   :alt: Sixteen parent footprints on the loaded cap, four layers on each side of the through hole, and the solved displacement over the upper cap.

   **Read your result.** Left: every coloured patch carries the traction,
   including the ring around the bore. Middle: the centre section shows
   four axial intervals per column. There is no material under the hole.
   Right: the colour is downward displacement on the top surface, in
   micrometres, not stress. The white disk was neither loaded nor solved.

If the assertion fails, check the feature and job paths, the sign of the
traction and the revision of the helpers. Do not edit the reported field
name. A balanced resultant checks a load, **not** the stress at the hole.
Next :doc:`change an outer round <crossing>`, :doc:`give a hole a floor
<../how-to/prepare-sweep>` or :doc:`verify stress against an exact field <shaft>`.
