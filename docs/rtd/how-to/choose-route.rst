Choose a solver from the files you have
========================================

Work on copies. Identify the **complete** design and the question first:
create a shared volume, solve a saved native feature, or inspect a past
study? These are distinct operations. A picture of a round or a file
extension cannot select a solver.

The dedicated cubic crossing currently needs Python for native replay and
fitted analysis. Its wide controls do not fit the ordinary Rust reader.
This is an experimental path, not a Rust-only deployment. The compiled
straight sweep and the crossing are not interchangeable.

Start with the model
---------------------

.. list-table:: Shortest safe route
   :header-rows: 1
   :widths: 23 43 34

   * - You have
     - Do this
     - Check before continuing
   * - An untreated straight sketch extrusion with at most one top removal
     - :ref:`Compile the whole definition <shared-native-sweep>` and retain the new feature. For an example use :doc:`../tutorials/first-volume`.
     - Is the opening through or blind? Does the shape meet the :doc:`sweep criteria <../reference/certified-sweeps>`?
   * - A compiled sweep needing a circular lip or a protected core insertion
     - Follow the last two procedures in :doc:`prepare-sweep`. Use the volumetric field for a non-product result.
     - A tilted inner station or a fillet is not a straight product. Do not force the axial field.
   * - The complete two-cut design with upper round and side bevel
     - To learn, :doc:`compile and reopen C5 <../tutorials/crossing>`. For a live document use :ref:`linked-fitted-thb` and the matching sidecar.
     - Require a shared revision and its matching sidecar. No omitted edge operation or automatic fallback.
   * - Another native feature with a Rust displacement job
     - Try :doc:`automatic preparation <prepare-sweep>` or select the :doc:`certified polynomial field <../tutorials/compact-pocket>` deliberately.
     - Inspect the preparation and basis **after** the solve. Validate any declared singular sets for this field.
   * - A surface, STEP, display mesh or saved result with no native input
     - Look for the original design and sidecar, or inspect the existing result as a snapshot. See :doc:`../explanation/immersion`.
     - No live shared solve from a skin. Even native immersion needs an admitted integration domain.

Select the study, not just the executable
-------------------------------------------

#. For a desktop design check that the host reports **native**, not
   **native tool + host Boolean** or **host only**. Save the document. Keep
   its companion and matching revision together. Resolve named supports by
   design identity, not proximity or STEP face number. If volume, bounding
   box or boundary checks fail, stop. Do not solve an older native body
   under a newer host picture.
#. For an ordinary unrefined Rust study, ``auto`` can first try the
   straight sweep. Ineligibility **before assembly** can leave the study
   on the ordinary physical or fitted path. If testing a specific method,
   use ``--preparation recipe`` or ``--preparation immersed`` where
   supported. Do not treat a numerical failure as an eligibility decision.
#. For local refinement choose **one** profile. ``--thb-levels`` on
   ``solve_native.py`` requests a :doc:`physical hierarchy <refine-physical>`.
   The dedicated **L0–L3** selector requests a :doc:`fitted hierarchy
   <../explanation/fitted-thb>`. Neither is the desktop **h0–h2** uniform
   subdivision control. Leave independent refinement steps empty for the
   dedicated worker.
#. Use a fresh output folder. Inspect the :doc:`receipt
   <../reference/shared-volume>` before comparing reactions, energies or
   stresses. If a method is missing, keep the refusal. Do not manually
   replace the field name or strip a feature to obtain a solve.

.. _reuse-fitted-assembly:

Check for reusable work on a second solve
-------------------------------------------

Optional, Linux, **shared fitted profile only**. Keep the original
study folder intact. Reuse is off by default. For a small comparison
start from the shell in :doc:`../tutorials/shared-study`, with ``FC`` and
the thread settings still set. The following runs two **new** L0/q4 jobs,
first with the same load, then with twice that traction. Set the environment
variable before launching a desktop companion if using the UI instead.

.. code-block:: bash

   export SCT_THB_REUSE=1
   python - <<'PY'
   import json, os, pathlib, shutil
   from fitted_study import calculate
   root = pathlib.Path(os.environ['CASE'])
   for factor in (1, 2):
       d = root.parent / f'load-{factor}'
       d.mkdir()
       shutil.copyfile(root/'feature.json', d/'feature.json')
       job = json.loads((root/'job.json').read_bytes())
       job['loads'][0]['vector_mpa'][2] *= factor
       (d/'job.json').write_text(json.dumps(job))
       r = calculate(d, 0, d.name, os.environ['FC'])
       print(d.name, r['reactions_n'], json.loads((d/'solution.json').read_bytes())['reuse'])
   PY
   unset SCT_THB_REUSE

The reaction should double. Compare ``solution.json`` with the cold run;
check ``marking.json`` separately if using L2 or L3. ``graph`` and
``scatter`` describe the sparse plan. ``stiffness`` can be true on a
load-only change. Then the assembled matrix is read directly: neither
volume products nor scatter need to be read. In that case ``products = 0``
and ``scatter = false`` do not imply reassembly. Otherwise
``products`` counts reused volume terms and ``integrated`` newly integrated
terms. For the load, ``traces`` counts hits and ``loaded`` newly integrated
traces. A previously populated cache can change the first line.

Use a trusted private home directory. The disposable data live under
``~/.cache/solidcraft-trivariate/thb-assembly``. The database limit is
12 GiB; allow extra space for the rollback journal. Do not copy them into the
model or the study. A changed implementation or missing entry can cause a
cold assembly. On corruption, stop the worker, set ``SCT_THB_REUSE=0`` and
restart in a new run directory. Never relax checks on the study itself.
:doc:`Why the numerical factorization is not shared <../explanation/round-and-reuse>`.
