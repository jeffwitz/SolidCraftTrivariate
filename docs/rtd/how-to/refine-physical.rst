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
uses the filleted pocket in the repository. The low depth limit here
exercises the geometry pilot and the final integration check.

.. code-block:: bash

   cargo build --release --locked --offline --example physical-grid-cells
   case_dir=docs/results/tutorial-pocket
   python3 scripts/solve_native.py --engine rust --adaptive-thb \
     --model "$case_dir/feature.json" --job "$case_dir/job.json" \
     --thb-levels 1 --max-dofs 90000 --output build/pocket-pilot

For the mechanical marking loop, use a fresh output directory and set
``--thb-levels 5`` or omit that option. Five is the maximum requested
depth by default. Swept-wall pilots may already use two levels.
The driver never reads a comparison solution. The previous
``--thb-levels`` option **alone** selects transverse refinement on
eligible sweeps, without mechanical marking.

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
* Count **free displacement components** after constraints. Also record
  this count for every FEM comparator, with any symmetry reduction.
  Compare profiles at fixed physical coordinates. An isolated maximum
  can change location when two nearby values exchange rank.

The ``seconds`` field includes all pilots and the final solve. Record
wall time around the full command separately to include certification
and output. See :ref:`the four run times and free DOF counts <crossed-cut-elapsed>`
and the
`crossed-cut study <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/adaptive-grid.md>`_
for an independent whole-solid FEM check with 995,340 free DOFs.
