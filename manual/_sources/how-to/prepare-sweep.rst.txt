Run a certified straight sweep
===============================

See :doc:`../reference/certified-sweeps` for what the certificates prove.
On an automatic Rust study at the initial resolution the driver now
tries a fitted sweep **first**, including the desktop's automatic profile.
It does not replace the editable parents or a request for explicit THB.
To use one compiled native volume for both STEP and mechanics, go to
:ref:`shared-native-sweep`. The first example uses the existing constructor.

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

.. _shared-native-sweep:

Compile one body for STEP and the field (opt-in)
-------------------------------------------------

Choose this route **when creating** a straight extrusion, not by changing
an analysis flag on an older feature. Use one complete, untreated sketch,
with at most one top removal. The example uses a through hole. Run from
the repository root, with the same dependencies as above:

.. code-block:: bash

   cargo build --locked --release --example compiled_sweep \
     --example physical-grid-cells --example solve_polynomial_native
   d=build/shared-sweep
   mkdir -p "$d"
   tool=target/release/examples/compiled_sweep
   "$tool" compile plate < tests/references/embedded_perforated_plate.recipe.json \
     > "$d/feature.json"
   "$tool" step < "$d/feature.json" > "$d/plate.step"
   python3 scripts/solve_native.py --engine rust --model "$d/feature.json" \
     --job docs/results/tutorial-pocket/job.json --preparation recipe \
     --output "$d/field"
   python3 - "$d" <<'PY'
   import json, pathlib, sys
   d = pathlib.Path(sys.argv[1])
   body = json.loads((d/'feature.json').read_bytes())['body']
   field = json.loads((d/'field/result.json').read_bytes())
   print(len(body['parents']), field['native_sweep_spans'])
   assert 'recipe_columns' not in field
   PY

Expect **16 native parents and 64 extracted spans**. The second number
counts four knot intervals per parent, not another 64 volumes in the CAD
document. The STEP file describes the exterior; it is **not** the input of
the solver. Keep the matching feature, job and release helper for field
readback. An identical field basis name alone does not distinguish this
route from the disposable columns above.

To reproduce the blind cut with unequal steps and the illustration in the
reference chapter, run the following after building the tools above. Only
the last command requires Matplotlib.

.. code-block:: bash

   d=build/shared-pocket
   mkdir -p "$d"
   tool=target/release/examples/compiled_sweep
   PYTHONPATH=scripts/experiments/recipe_hex python3 - > "$d/recipe.json" <<'PY'
   import json, annulus
   p = annulus.plate(3, 4, 0, 0)
   p['height_mm'] = 17
   p['operations'][0]['z_interval_mm'] = [1, 17]
   print(json.dumps(p))
   PY
   "$tool" compile floor < "$d/recipe.json" > "$d/feature.json"
   "$tool" step < "$d/feature.json" > "$d/solid.step"
   cp docs/results/tutorial-pocket/job.json "$d/job.json"
   python3 scripts/solve_native.py --engine rust --model "$d/feature.json" \
     --job "$d/job.json" --preparation recipe --output "$d/field"
   PYTHONPATH=scripts python3 scripts/manual_atlas/shared_sweep.py "$d"

Open ``build/shared-pocket/shared-volume.png``. This case has 28 parents
and 76 spans. Only the upper land is loaded.
Check the reaction against the area of a 24 mm square minus the ellipse
of semi-axes 3 and 4 mm, multiplied by 1 MPa. This check does not validate
local stresses. See :doc:`../reference/certified-sweeps` for the station rule.

The Rust API accepts a whole replacement with ``recompile_sweep`` and
leaves the old revision untouched on refusal. Redirect command output to a
**new** file, never over the input. This is not a switch for the SolidCraft
plug-in, incremental treatments, host undo or general selection migration.

Treat the upper lip without cutting a neighbouring cell
-------------------------------------------------------

Use a circular opening, not the ellipse above. The identifier following
``rim`` belongs to the design operation. It is not a patch index. Supply
an exact size in mm as numerator and denominator. For equal chamfer
setbacks use ``chamfer`` instead of ``fillet``. With the tools built as
above, run from the project root:

.. code-block:: bash

   d=build/local-opening
   tool=target/release/examples/compiled_sweep
   PYTHONPATH=scripts/experiments/recipe_hex python3 scripts/manual_atlas/local_rim.py "$d"
   "$tool" rim bore fillet 1 1 < "$d/base.json" > "$d/round.json"
   "$tool" step < "$d/round.json" > "$d/round.step"
   "$tool" unrim bore < "$d/round.json" > "$d/restored.json"
   cmp "$d/base.json" "$d/restored.json"

The script also creates ``chamfer.json``, ``fillet.json`` and the cutaways
in ``local-rim.png``. The original, bevelled and rounded bodies are separate
**revisions**. Each has one native lattice per parent. Removal restores
the original revision. If the size cannot be certified, the command fails;
never redirect it over a working revision. This operation is not enabled
for general spline offsets or partial edge selections.

Use the updated release helpers to run the treated revision:

.. code-block:: bash

   d=build/local-opening
   python3 scripts/solve_native.py --engine rust --model "$d/round.json" \
     --job docs/results/tutorial-pocket/job.json --preparation recipe --output "$d/field"

For this R1 example expect ``recipe_rational_volume_c0``, 96 extracted cells
and a vertical reaction of about 497.460 N. This is the area of a 24 mm
square minus a disk of radius 5 mm under 1 MPa. Neither the round nor the
wall is loaded. On the treated body **all** displacement joins are C⁰;
only the geometry edit is local. The solve does not preserve the bare
sweep's axial C¹ space, or certify the peak stress on the round.

To reproduce the **offline** mixed meridian in the reference chapter,
keep the three native revisions from the previous example and run:

.. code-block:: bash

   PYTHONPATH=.:scripts/experiments/recipe_hex python3 scripts/manual_atlas/prism_meridian.py build/local-opening

The output is ``prism-meridian.png``. The mixed calculation is an experiment,
not a file conversion: ``round.json`` is still the all-hex native body.

Insert a pocket inside an existing collar
-----------------------------------------

Unlike the earlier through-hole example, start with an already compiled
**solid**, then insert the removal record. Do not compile the finished
recipe as a new stock. The two procedures can produce different parameter
maps for the same design. Run in a new directory:

.. code-block:: bash

   d=build/local-cavity
   mkdir -p "$d"
   tool=target/release/examples/compiled_sweep
   PYTHONPATH=scripts/experiments/recipe_hex python3 - "$d" <<'PY'
   import json, pathlib, sys, annulus
   d = pathlib.Path(sys.argv[1])
   p = annulus.plate(3, 3, 0, 0)
   p['height_mm'] = 8
   cut = p['operations'].pop()
   cut['z_interval_mm'] = [1.5, 8]
   (d/'solid.recipe.json').write_text(json.dumps(p))
   (d/'removal.json').write_text(json.dumps(cut))
   PY
   "$tool" compile cavity < "$d/solid.recipe.json" > "$d/solid.json"
   "$tool" insert "$d/removal.json" < "$d/solid.json" > "$d/pocket.json"
   "$tool" rim bore chamfer 1 2 < "$d/pocket.json" > "$d/bevel.json"
   "$tool" rim bore fillet 1 2 < "$d/pocket.json" > "$d/fillet.json"
   "$tool" step < "$d/fillet.json" > "$d/fillet.step"
   "$tool" unrim bore < "$d/fillet.json" > "$d/restored-pocket.json"
   "$tool" uncut bore < "$d/restored-pocket.json" > "$d/restored-stock.json"
   cmp "$d/restored-pocket.json" "$d/pocket.json"
   cmp "$d/restored-stock.json" "$d/solid.json"
   python3 scripts/manual_atlas/local_cavity.py "$d"

.. figure:: ../reference/images/local-cavity.png
   :class: atlas
   :alt: Four revisions retaining eight blue parents; the new pocket floor ends inside the green ring.

   End the change inside the ring. At the wall the first station is
   1.5 mm high. At the protected interface it is still 2 mm. No floor
   knot was inserted into a blue parent. Both lip edits use the same pocket.

The four central parents of this stock are replaced. The other eight,
including their 32 spans, are unchanged. This is a fixed replacement
region, not a search for the smallest one. The example uses regular curved
hexes. If an opening or treatment reaches the protected sides, the command
refuses the edit rather than enlarging the region or reverting to a global
partition. See :doc:`../reference/certified-sweeps` for the certification
and map distinction. This operation is not in the host plug-in.

For the mechanical check use the native feature, not the STEP:

.. code-block:: bash

   python3 scripts/solve_native.py --engine rust --model "$d/fillet.json" \
     --job docs/results/tutorial-pocket/job.json --preparation recipe --output "$d/field"

Check for ``recipe_rational_volume_c0`` on 108 extracted cells. The reaction
under 1 MPa on the upper land is (576 − π × 3.5²) N. The inclined
interior faces are not product maps. The field uses the full physical
Jacobian, not common layer heights. This force check does not qualify
local stress peaks.
