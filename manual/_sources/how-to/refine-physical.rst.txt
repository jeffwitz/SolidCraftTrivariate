Refine a physical spline field automatically
=============================================

Use this route for a connected native solid with one complete planar
base clamp, one constant traction on a different complete feature
and a homogeneous isotropic material. Use a displacement job with
order at least four and no refinement steps. Keep the model and the
job unchanged. You need Rust, NumPy and SciPy.

Run a bounded study
-------------------

From the project root, choose a fresh output directory. This example
uses the filleted pocket in the repository. The initial grid for this part
already reaches the requested depth. One solve at the requested
quadrature order is sufficient.

.. code-block:: bash

   cargo build --release --locked --offline --example physical-grid-cells
   case_dir=docs/results/tutorial-pocket
   python3 scripts/solve_native.py --engine rust --adaptive-thb \
     --model "$case_dir/feature.json" --job "$case_dir/job.json" \
     --thb-levels 1 --max-dofs 90000 --output build/pocket-pilot

Rebuild the helper when updating the checkout. Both THB modes now run
the volume quadrature in Rust. For a numerical control, set
``SCT_THB_MOMENTS=numpy`` and use a separate output directory. Both
paths recompute the volume moments at the chosen order. The linear
solver choice is independent of this switch.

SciPy SuperLU remains the default. On Linux, if a separately installed
LP64 ``libmkl_rt.so.3`` is already on the library search path, prefix
the same command with the following environment settings to select
the alternative direct solver. Use a fresh output directory.

.. code-block:: bash

   SCT_THB_DIRECT=mkl MKL_NUM_THREADS=3 MKL_THREADING_LAYER=GNU \
     OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1 \
     python3 scripts/solve_native.py --engine rust --adaptive-thb \
       --model "$case_dir/feature.json" --job "$case_dir/job.json" \
       --thb-levels 1 --max-dofs 90000 --output build/pocket-pilot-mkl

Check ``thb_solver`` in the result. The
`two runs on the filleted pocket <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/thb-moments.md#a-second-geometry-and-the-solver-choice>`_
used the same 30,276 free displacement DOFs.

For the mechanical marking loop, use a fresh output directory and set
``--thb-levels 5`` or omit that option. Five is the maximum requested
depth by default. Swept-wall pilots may already use two levels.
The driver never reads a comparison solution. The previous
``--thb-levels`` option **alone** selects transverse refinement on
eligible sweeps, without mechanical marking.

Choose the solve schedule
-------------------------

With ``--adaptive-thb``, use one of the following options.

* **Default** (``--thb-schedule adaptive``). Spend a pilot solve only
  while its indicators can select another refinement. A known depth
  or pass limit triggers the requested quadrature order directly.
* **Order check** (``--thb-schedule check-order``). Reproduce the older
  schedule. At orders above six it also solves the last grid at order
  six. Support decisions can change with quadrature, so check the free
  dimension and freeze the extension for a fixed-space study.
* **Swept-wall prediction** (``--thb-schedule predict``). On a concave
  sweep with a nested curvature band at every requested depth, start
  one level short of the limit. Use one mechanical solve to add cells
  to the geometric bands before the final solve. The splits remain
  transverse to the sweep. Prefer the standard schedule when stresses
  vary along the sweep. The predictor changes the space.

To try prediction on the archived crossed cut, choose a fresh output
directory and run these commands from the project root.

.. code-block:: bash

   case_dir=build/thb-prediction
   mkdir -p "$case_dir"
   unzip -n docs/results/crossed-localization/inputs.zip -d "$case_dir"
   python3 scripts/solve_native.py --engine rust --adaptive-thb \
     --thb-schedule predict --thb-levels 5 --max-dofs 90000 \
     --model "$case_dir/feature.json" --job "$case_dir/job.json" \
     --output "$case_dir/result"

Check ``thb_adaptivity.predicted``. At depths below four, on spatial
seeds, with missing curvature bands or if the predicted initial grid
exceeds the resource limits, the standard adaptive loop takes over.
A budget rejection of the **next** grid retains the last affordable
grid. Always inspect the stop reason and the achieved depth.

Read the reason for stopping
-----------------------------

.. code-block:: bash

   python3 - build/pocket-pilot/result.json <<'PY'
   import json, sys
   with open(sys.argv[1]) as f:
       result = json.load(f)
   report = result["thb_adaptivity"]
   print("Calculation (s)", round(result["seconds"], 2))
   print("Seed", report["seed"], "stop", report["stop"])
   print("Depth, quadrature, free displacement DOFs, indicator, energy (N mm)")
   for step in report["history"]:
       print(*(step[k] for k in ("depth", "order", "free_dofs",
                                 "indicator", "energy_n_mm")))
   PY

* ``depth_limit``, ``pass_limit``, ``no_new_cells`` and budget stops leave
  the accuracy question open. A rejected candidate can cost work even
  though it adds no unknowns to the saved solution.
* ``stable`` and ``equilibrium`` describe the measured diagnostics.
  ``order_sensitive`` calls for a closer look at integration. A final
  row labelled ``requested_order`` repeats the accepted grid at the
  requested order. It is not an extra refinement.
* ``terminal_order`` means the grid was solved directly at the requested
  order. Changes from a previous row can include changes in both grid
  and integration order. They do not establish quadrature stability.
* Count **free displacement components** after constraints. Also record
  this count for every FEM comparator, with any symmetry reduction.
  Compare profiles at fixed physical coordinates. An isolated maximum
  can change location when two nearby values exchange rank.

Read the timings
----------------

In ``commands.json``, each THB pass reports the quadrature order, sample
count, volume and boundary times, assembly time and linear solve time.
The ``assembled`` message gives cumulative time since the start of the
pass. Adding it to the stage times would count some work twice.

The ``seconds`` field includes all pilots and the final solve. Record
wall time around the full command separately to include certification
and output. See :ref:`the four run times and free DOF counts <crossed-cut-elapsed>`
and the
`crossed-cut study <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/adaptive-grid.md>`_
for an independent whole-solid FEM check with 995,340 free DOFs.
