Refine a physical spline field automatically
=============================================

Use this route for a connected native solid with one complete planar
base clamp, one constant traction on a different complete feature
and a homogeneous isotropic material. Use a displacement job with
order at least four and no refinement steps. Keep the model and the
job unchanged. You need Rust, NumPy and SciPy.

These are **immersed** calculations on supported native material, not
an import path for a free-standing B-rep. For shared C5 and fitted levels
L0–L3 use :doc:`../tutorials/shared-study`. To compare field locations see
:doc:`../explanation/immersion`.

See :doc:`check-field-contract` to identify the displacement basis and
:ref:`compare the two tips <crossed-field-maps>` before and after THB.

Choose a calculation
--------------------

* **Preview.** Use ``--preparation immersed`` without refinement flags
  to require a uniform physical grid. Check for ``physical_q2_c1``.
  Without this option :doc:`prepare-sweep` takes precedence on an
  eligible extrusion. Do not mix the option with explicit THB.
* **Refine.** Use ``--adaptive-thb --max-dofs N`` with a free displacement
  component budget. Start here to investigate a concentration. The driver
  can stop at the budget before the location or magnitude stabilizes.
* **Check integration.** Add ``--thb-schedule check-order`` to the adaptive
  run to separate a change of quadrature from a change of space. Compare
  the same physical profiles. Record the solver, DOFs and elapsed time.

Do not switch the field while comparing grids. For a known swept wall,
``--thb-levels`` alone selects a prescribed transverse hierarchy. It requires
the sweep direction to be compatible with the clamp. It does not choose
locations from the computed residual.

Read the stress diagnostic
--------------------------

The physical displacement lives on an immersed Cartesian spline grid. The
native rational maps describe the integration domain. Geometry certification
alone cannot certify a stress map. In ``result.json``, compare three quantities.

* ``relative_residual`` checks the algebraic solve on the selected space.
* ``equilibrium_indicator.indicator`` measures a dimensionless residual
  inside the material and on free and loaded surfaces. Its two raw squared
  terms are ``volume_squared`` and ``natural_squared``. A near-zero jump
  between smooth patches can coexist with poor local equilibrium.
* ``equilibrium_leaf`` lists normalized contributions on the actual
  mechanical leaves. The square root of the sum of their squares gives
  the global indicator. See :doc:`../reference/cad-to-iga` for the
  derivation and the limitations of surface sampling.

In the exported VTU, color by **equilibrium_leaf** to locate regions to
inspect, then compare the same stress profile on a finer grid. Each display
cell samples one mechanical leaf. Several cells may sample the same leaf
and narrow leaves can be missed. Never sum the visualization values.

**Interpretation.** An indicator of 0.1 does not mean 10% stress error.
No indicator here establishes convergence at a sharp edge. The optional
post-processor shows the global value beside the contour and warns about
unverified peaks. A new archive without a diagnostic starts on displacement.
Older archives may reopen directly on stress with equilibrium unavailable.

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

Choose the linear solver
------------------------

The common physical C¹ driver probes the optional LP64 PARDISO library
on Linux. The probe solves a tiny system in a separate process. If the
library is missing or incompatible, automatic selection uses SciPy SuperLU.
A factorization or equilibrium failure during the study stops the run.
The installer does not bundle MKL.

* Leave ``SCT_THB_DIRECT`` unset for automatic selection. Set it to
  ``scipy`` to use the portable solver or ``mkl`` to require PARDISO.
* Make ``libmkl_rt.so.3`` available through your Python environment,
  ``MKLROOT``, the system loader or the directory
  ``~/.local/share/solidcraft-trivariate/mkl``. A symbolic link to an
  existing installation suffices.
* The default PARDISO limit is four threads within the CPU affinity
  mask. Use ``SCT_THB_THREADS`` to choose another positive limit.
  The Rust integration workers run separately.

To require PARDISO on an installed workstation, use a fresh output directory.

.. code-block:: bash

   SCT_THB_DIRECT=mkl SCT_THB_THREADS=4 \
     python3 scripts/solve_native.py --engine rust --adaptive-thb \
       --model "$case_dir/feature.json" --job "$case_dir/job.json" \
       --thb-levels 1 --max-dofs 90000 --output build/pocket-pilot-mkl

Read ``linear_backend`` in the physical command record and
``linear_solver`` and ``linear_thread_limit`` in the result.
For adaptive runs, a repeated grid can reuse the load at identical
face order. If the hierarchy, constraint map and sparse structure
still match, PARDISO reuses symbolic analysis and refactors a changed
operator. All cached data expire when the solve ends. Set
``SCT_THB_REUSE=off`` for a fresh factorization on every pass.
The experimental ``pcg`` option uses the pilot factor only as a
preconditioner. It checks curvature along the iterative path and
does not check all pivots of the new matrix.

See the
`implementation and validation record <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/thb-solver-options.md>`_
and the earlier
`filleted pocket comparison <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/thb-moments.md#a-second-geometry-and-the-solver-choice>`_
at 30,276 free displacement DOFs.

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
grid. With native integration, the driver can sometimes prove that a
new candidate exceeds the budget using only part of its rule.
``rejected_dof_lower_bound`` records this minimum. A fully counted
rejection uses ``rejected_dof_budget``. The final solution always uses
the requested integration order. Inspect the stop reason and achieved depth.

Try a matrix-free correction
-----------------------------

Use this on an adaptive study with two quadrature orders on the same
grid. This example requests both orders deliberately. It serves as a
numerical check, and can take longer than a single direct solve.

.. code-block:: bash

   case_dir=docs/results/tutorial-pocket
   SCT_THB_REUSE=matrix-free python3 scripts/solve_native.py \
     --engine rust --adaptive-thb --thb-schedule check-order \
     --model "$case_dir/feature.json" --job "$case_dir/job.json" \
     --thb-levels 1 --max-dofs 90000 --output build/pocket-correction

The first pass assembles the pilot. The next pass can use the new
moments directly with the old factors as a preconditioner. Each entry
in ``thb_adaptivity.history`` reports ``matrix_free``. A false value
means that pass assembled its operator. If only weak extrapolation rows
become active or inactive, the current extension is used with the old
preconditioner. A new grid, new independent coefficients or different
values on common rows need fresh assembly. A terminal grid solved just once
gains nothing from this option. Both SciPy and PARDISO are supported. A failed
correction stops the calculation.

Additional experiments use the same command with different environment
variables. Keep a separate output directory for each comparison.

* Replace ``SCT_THB_REUSE=matrix-free`` with ``SCT_THB_REUSE=two-level``
  to use an additive Schwarz smoother and a Galerkin base solve in
  place of the fine factor. This can reduce memory and cost more iterations.
* Add ``SCT_THB_STENCIL=rust`` for parallel row assembly within the stencil
  budget. The standard path uses NumPy. Rebuild the Rust helper first.
* Add ``SCT_THB_INTEGRATION=product`` to integrate proven axis-aligned
  box and extrusion factors analytically. Remaining directions retain
  Gauss panels. This **changes quadrature** and can change the selected
  space. Compare at several orders before interpreting a stress peak.

All four options run on the CPU. No matrices are saved. See the
`operator derivation and checks <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/thb-action.md>`_.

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
For adaptive runs, ``pass_s`` includes the estimator. On Linux the
solver and child process RSS values are high-water marks in KiB
through that pass. They do not measure simultaneous memory use.

The ``seconds`` field includes all pilots and the final solve. Record
wall time around the full command separately to include certification
and output. See :ref:`the four run times and free DOF counts <crossed-cut-elapsed>`
and the
`crossed-cut study <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/results/adaptive-grid.md>`_
for an independent whole-solid FEM check with 995,340 free DOFs.
