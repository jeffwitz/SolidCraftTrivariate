Run a certified straight sweep
===============================

See :doc:`../reference/certified-sweeps` for what the certificates prove.
On an automatic Rust study at the initial resolution the driver now
tries a fitted sweep **first**, including the desktop's automatic profile.
It does not replace the editable parents or a request for explicit THB.

Reproduce the simplest automatic job
-------------------------------------

From the repository root, use Rust and Python with NumPy, SciPy and gmpy2.
The following creates a complete native extrusion and runs a v1 job with
one clamp and a constant traction. Use a fresh directory for each result.
The example reuses the load specification, not the geometry, of the
pocket tutorial.

.. code-block:: bash

   cargo build --locked --release --example native_mechanics_witness \
     --example physical-grid-cells --example solve_polynomial_native
   d=build/first-sweep
   target/release/examples/native_mechanics_witness "$d" extrusion
   python3 scripts/solve_native.py --engine rust --model "$d/feature.json" \
     --job docs/results/tutorial-pocket/job.json --output "$d/auto"
   python3 - "$d/auto/result.json" <<'PY'
   import json, sys
   with open(sys.argv[1]) as f:
       result = json.load(f)
   for name in ('field_basis', 'degree', 'analysis_cells', 'c1_faces',
                'c0_only_faces', 'free_dofs', 'reaction_force_n',
                'relative_residual', 'recipe_unavailable'):
       print(name, result.get(name))
   PY

Expect ``recipe_rational_axial_c1``, degree ``[4, 4, 3]``, 48 analysis
cells and 36 smooth joins. The horizontal face is 12 × 16 mm². A downward
1 MPa load gives a 192 N upward reaction. This checks load selection and
balance, **not** local stress accuracy. The three field degrees are not
the degrees of every original CAD map. The stored ``recipe_columns``
retain homogeneous controls, wall provenance and exact map bounds.

Compare or insist on a route
-----------------------------

Keep the same model and job; change the directory and preparation only:

.. code-block:: bash

   python3 scripts/solve_native.py --engine rust --model "$d/feature.json" \
     --job docs/results/tutorial-pocket/job.json --preparation immersed \
     --output "$d/immersed"

* ``--preparation recipe`` requires certified columns. Try it on
  ``docs/results/tutorial-pocket/feature.json`` instead: that history
  has later edits and must be refused. A raw complete ``sketch_layers_v2``
  can also be the model, with the same job. A raw sketch has no alternate
  native volume and therefore **cannot** fall back.
* ``--preparation immersed`` requires the independent physical preview on
  an eligible native body. For adaptive THB, drop this option and follow
  :doc:`refine-physical`.
* The default ``auto`` attempts the new construction on an untreated
  extrusion, with no removal or one through or blind removal starting
  from the top. It requires the complete base clamp ``start``, one
  constant traction on ``end``, homogeneous displacement formulation,
  empty refinement steps and order 8–32. Both the exact geometry and the
  field must fit the documented search and storage budgets.
* Unsupported geometry, absent gmpy2 or unsupported loading **before
  assembly** can leave the automatic native study on the existing
  immersed or fitted path. Inspect ``field_basis`` and
  ``recipe_unavailable`` when present. A changed input, inconsistency in
  native replay or numerical failure stops the calculation; there is no
  retry with a different mechanical space.

An explicit field, other engine, uniform refinement, stiffness export
or a physical THB request has its own contract. Read
:doc:`check-field-contract` before comparing different runs. The
`capability specification <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/recipe-sweep.md>`_
lists the exact search bounds and the qualification commands.
