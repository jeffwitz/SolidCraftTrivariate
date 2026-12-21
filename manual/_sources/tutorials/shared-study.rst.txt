Solve the shared crossing and check its archive
================================================

Where did the load go? On the nominal **C5** part the flat top ends at
the round and excludes the through opening. We will apply a pressure of
1 MPa on that plateau, check its resultant and reopen the saved data.
This advanced lesson calls the **same fitted worker** as the dedicated
profile, without an interactive window. It does not create, register or
modify a SolidCraft document. Prefer :doc:`first-volume` on a small machine.

1. Recover your own inputs
---------------------------

Finish :doc:`crossing` first. Use the same Linux checkout, Python 3.11+
environment with assertions enabled and a fresh shell. We add VTK and
cryptography alongside the packages in that lesson. You will also need
an LP64 MKL installation providing ``$MKLROOT/lib/libmkl_rt.so.3`` and
the adapted FieldCraft CLI. The viewer build in
:ref:`linked-fitted-thb` installs that CLI (``bash scripts/build_fieldcraft_post.sh``
with the desktop build dependencies). No plugin or key is needed here.
Allow several minutes and several GiB of RAM even for L0. Run one job at a time.

.. code-block:: bash

   source build/cross-env/bin/activate
   python -m pip install vtk cryptography
   export LD_LIBRARY_PATH="$MKLROOT/lib:${LD_LIBRARY_PATH:-}"
   export MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1
   export PYTHONPATH="$PWD/scripts:$PWD" SCT_THB_REUSE=0
   export FC="$HOME/.local/share/solidcraft-trivariate/fieldcraft-post/bin/fieldcraft-cli"
   test -x "$FC"
   test -f "$MKLROOT/lib/libmkl_rt.so.3"
   export CASE="$PWD/build/cross-lesson/pressure"
   mkdir "$CASE"
   cp build/cross-lesson/original.json "$CASE/feature.json"
   python - <<'PY'
   import json, os, pathlib
   job = json.loads(pathlib.Path('docs/results/tutorial-pocket/job.json').read_bytes())
   job['order'] = 4
   job['plan']['max_cells'] = 30000
   print(job['material'], job['supports'], job['loads'])
   (pathlib.Path(os.environ['CASE'])/'job.json').write_text(json.dumps(job))
   PY

Verify **70,000 MPa**, **0.33**, all three components fixed on ``start``
and **(0, 0, −1) MPa** on ``end``. We reuse a job template, not the pocket.
The original order 8 is inappropriate for this profile. The cell budget
limits **macro cells**, not the number of displacement components.

2. Solve without importing the STEP
------------------------------------

.. code-block:: bash

   python - <<'PY'
   import os, pathlib
   from fitted_study import calculate
   root = pathlib.Path(os.environ['CASE'])
   result = calculate(root, 0, root.name, os.environ['FC'])
   print(result['field_basis'], result['continuity'], result['free_dofs'])
   print(result['fieldcraft_archive'])
   PY

The second argument is the **highest local level**, not the Gauss order.
While the worker runs you can read ``build/cross-lesson/pressure/fitted.log``
in another terminal. It replays the design, checks the extracted maps against
the saved lattice and derives ``source.step``. Do not copy in another mesh.
If the worker refuses, inspect the log and retry in a fresh directory only
after fixing the cause.

3. Close the calculation and check the files
----------------------------------------------

.. code-block:: bash

   python - <<'PY'
   import json, math, os, pathlib
   from fitted_study import verify
   d = pathlib.Path(os.environ['CASE'])
   def load(name):
       return json.loads((d/(name+'.json')).read_bytes())
   r, g, s = map(load, ['fitted', 'geometry', 'solution'])
   print(verify(r, d/'feature.json', d/'job.json', 0, d.name))
   assert r['field_basis'] == 'recipe_fitted_thb'
   assert r['native_parents'] == 64 and r['hexes'] == r['thb_spans'] == 6574
   assert r['free_dofs'] == 168765 and not (d/'hex.jsonl.gz').exists()
   assert (d/'source.step').read_bytes() == (d.parent/'outside.step').read_bytes()
   print('Top [mm²]:', g['top_area'], 'Reaction [N]:', r['reactions_n'])
   print('Energy [N mm]:', r['energy_n_mm'], 'Residual:', r['relative_residual'])
   assert math.isclose(r['reactions_n'][2], g['top_area'], rel_tol=1e-4)
   assert r['relative_residual'] < 1e-8 and s['imbalance'] < 1e-8
   PY

Expect about **3,066.95 N upwards** and **1.892 N·mm** of strain energy.
Area and force have the same numerical value here only because the
pressure is 1 N/mm². Compare the
sketch-based plateau with the quadrature area in ``solution.json``.
The receipt check binds the model, geometry, job, coefficients, VTU and
archive. It is not a bound on local stress.

.. figure:: ../reference/images/c5-pressure-l0.png
   :class: plate
   :alt: One field span per macro at L0 and one-sided von Mises stresses on the unloaded walls of the cutouts.

   **Your L0 study, Gauss 4.** Hide the stock to locate the cut walls.
   Each quadrilateral on the left is a macro face. The right view samples
   the fitted coefficients on those faces, without blending stress across
   joins. Colours saturate at 8 MPa, not at the maximum. Display smoothing
   and camera position may differ in FieldCraft. Compare with
   :doc:`local refinement <../explanation/fitted-thb>`.

Keep the run folder in place. If you have the adapted desktop and its
Rust helpers, open this *detached* result with
``python3 scripts/fieldcraft_study.py --open-fitted "$CASE"``. For a live
CAD selection follow :ref:`linked-fitted-thb` instead. To try the same
part with twice the traction, :ref:`check assembly reuse <reuse-fitted-assembly>`.
