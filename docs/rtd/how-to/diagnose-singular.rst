Diagnose a refused or sensitive native solve
=============================================

Use this guide for ``certified-polynomial-q2-c0``. If the **shared**
compiler refused an edit, keep the previous revision. Check the original
span coordinates, the :ref:`regular-span-certificate` and the specific
:doc:`layout constraints <../explanation/round-and-reuse>`. Quadrature
settings in this guide cannot admit that edit.

Keep the native revision, material, supports and load fixed. Record
the selected field, h level, job quadrature order and output path.
Use :doc:`../tutorials/compact-pocket` as a known input.

.. figure:: ../_static/atlas/fold.svg
   :class: atlas
   :alt: Regular, compressed and reversed parameter grids.

   Inspect orientation before changing integration order. Only the right example turns back into itself.

Locate the first failed stage
-------------------------------

#. **No edited body.** Read the CAD diagnostic. A witnessed negative
   determinant requires a different construction or partition. A negative
   Bernstein coefficient on its own is inconclusive. The
   `sector investigation <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/cap-plan/sector.md>`_
   illustrates narrow folds near displaced corners.
#. **No conforming view.** Check interface coverage, orientation and
   the cell budget. Verify the input history and identify which
   restrictions propagate. A larger quadrature order cannot repair
   inconsistent topology.
#. **No local proof.** Check the class in :doc:`../reference/singular-maps`.
   For a collapsed trace verify that all controls project to one point.
   Keep the CAD body if analysis declines it. Do not clamp a determinant
   or remove integration points.
#. **No solution.** Inspect ``commands.json`` in the output directory
   if the executable ran. Check the semantic selections on this revision,
   force units, constraints and solver residual. An empty selection and
   a singular parameterization require different fixes.

Isolate integration sensitivity
--------------------------------

After the tutorial, run this pair from the repository root with fresh
output folders. Each run uses the same archived q8 job.

.. code-block:: sh

   out=build/pocket-lesson
   unzip -o docs/reviews/s56-singular-rust/reception.zip job-q8.json -d "$out"
   for rule in auto tensor; do
     python3 scripts/solve_native.py --engine rust --field certified-polynomial-q2-c0 \
       --rust-polynomial target/iter/examples/solve_polynomial_native \
       --model "$out/fillet/feature.json" --job "$out/job-q8.json" \
       --quadrature "$rule" --stiffness --output "$out/$rule-q8"
   done

Check the DOF counts before comparing energies. For a small case compare
the complete stiffness matrices in a common basis. Use the
`comparison routines <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/s56-singular-rust/compare.py>`_
when crossing from Rust to SciPy. Repeat with the archived q12 and q16
jobs and distinct output folders. Tensor mode is diagnostic and retains
the admission checks. Keep h fixed during this test.

If the field looks discontinuous, inspect each side at interior points.
C⁰ displacement coupling allows different stress traces. Changing
FieldCraft's color limits or deformation scale only changes the display.
