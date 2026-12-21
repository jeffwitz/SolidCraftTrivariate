Identify the field and check a study
==========================================

Find the study directory and first check which **receipt** it contains.
A ``.fieldcraft`` display archive alone is not a set of solver inputs.

Check a shared fitted run
--------------------------

#. For ``fitted.json`` check ``engine = fitted-thb``, ``field_basis =
   recipe_fitted_thb`` and ``continuity = C0 macro traces``. Verify
   ``native_parents`` and ``step_sha256`` against the saved revision.
   Check revision and job against the
   intended inputs; a valid receipt for a different part is not a match.
#. In the :doc:`dedicated desktop <solidcraft-fieldcraft>` reopen only
   after the companion verifies the archive, views and coefficients.
   For a terminal example follow :doc:`../tutorials/shared-study`. Never
   add a second mesh, reassign a parent or edit a hash to force readback.
#. Compare ``fitted_level``, ``hexes``, ``thb_spans`` and ``free_dofs``.
   Check the reaction against the traction times the **remaining**
   loaded area. Read :doc:`../reference/shared-volume` for units and
   filenames. Use the fitted worker to verify this field.

Identify a Rust field
----------------------

Open the study's ``result.json`` and look at ``field_basis`` first.
The engine name, model hash and ``continuity = auto`` alone are
insufficient. Compare the archived feature and mechanical job, including
loads, clamp, order, support extension and refinement limits.

* ``recipe_rational_axial_c1`` is a :doc:`certified straight sweep
  <prepare-sweep>`. ``degree`` describes the section and axial field;
  ``c1_faces`` and ``c0_only_faces`` count analysis interfaces, not
  permanent CAD parents. An immersed result can carry a
  ``recipe_unavailable`` reason if the sweep was declined.
* ``physical_q2_c1`` is the immersed field. Look for ``thb`` and
  ``thb_adaptivity`` to distinguish a hierarchy and its selection method.
  An h level of zero is compatible with local THB. The face counts
  describe a single field crossing every paired face.
* ``polynomial_Q2_C0`` is the fitted C⁰ control. Reproduce the pair
  with :ref:`pocket-h2-replay`.
* ``polynomial_Q2_selective_C1`` is fitted. The face counts record the
  actual selected constraints. ``c1_interparent_faces`` is a subset of
  ``c1_faces``. A value of zero there can coexist with many internal
  C¹ joins.
* Read ``physical_grid_unavailable`` if present. It records an
  eligibility failure before the fitted calculation. Explicit fitted
  requests do not need that reason. Other historical and experimental
  identifiers require their own contracts.
* Use ``free_dofs`` for independent displacement components after
  supports. The raw scalar lattice and the number of grid samples
  are different counts.

For an eligible automatic native job, follow :doc:`refine-physical`
to run the uniform and THB calculations. To force a fitted reference
outside desktop mode, specify the certified polynomial field.
Use ``--no-auto-continuity`` in place of ``--auto-continuity`` for C⁰.

Check the right quantity at a join
-----------------------------------

1. Take a pair of faces from the saved connectivity. Use the orientation
   and the common parameter **region** to evaluate the same physical
   point from both sides. A mismatch in position invalidates the probe.
2. Compare the displacement traces first. C⁰ constrains their values,
   not the entire displacement gradient. For a promoted physical C¹ join
   compare gradients after applying the inverse map on each side.
3. For equilibrium, compare the two stress tensors acting on **one**
   unit normal. With outward normals instead, add the two tractions.
   A difference of von Mises values is not a traction residual. A small
   sampled residual does not prove that the wall stress is accurate.

For the individual checks and their limits see :doc:`../reference/cad-to-iga`.
