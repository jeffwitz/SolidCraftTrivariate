Identify the field and check a fitted seam
==========================================

Find the study directory and first check which **receipt** it contains.
A ``.fieldcraft`` display archive alone is not a set of solver inputs.

Check a shared fitted run
--------------------------

#. For ``fitted.json`` check ``engine = fitted-thb``, ``field_basis =
   recipe_fitted_thb`` and ``continuity = C0 macro traces``. A nonzero
   ``native_parents`` and a ``step_sha256`` distinguish the shared path
   from the earlier two-model worker. Check revision and job against the
   intended inputs; a valid receipt for a different part is not a match.
#. In the :doc:`dedicated desktop <solidcraft-fieldcraft>` reopen only
   after the companion verifies the archive, views and coefficients.
   For a terminal example follow :doc:`../tutorials/shared-study`. Never
   add a second mesh, reassign a parent or edit a hash to force readback.
#. Compare ``fitted_level``, ``hexes``, ``thb_spans`` and ``free_dofs``.
   Check the reaction against the traction times the **remaining**
   loaded area. Read :doc:`../reference/shared-volume` for units and
   filenames. Do not apply the polynomial jump script below to this field.

Identify a Rust field
----------------------

Open the study's ``result.json`` and look at ``field_basis`` first.
The engine name, model hash and ``continuity = auto`` alone are
insufficient. Compare the archived feature and mechanical job, including
loads, clamp, order, support extension and refinement limits.

* ``recipe_rational_axial_c1`` is a :doc:`certified straight sweep
  <prepare-sweep>`. ``degree`` describes the section and axial field;
  ``c1_faces`` and ``c0_only_faces`` count analysis interfaces, not
  permanent CAD parents. The parent jump measurement below does not
  apply to this result. An immersed result can carry a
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

Reproduce the earlier seam experiment
--------------------------------------

This section and the following checks use the archived solid with two
intersecting cuts, not the shared revision. Read :doc:`../reference/field-contract`
before interpreting the plots.

Run from the repository root with Rust, Python 3, NumPy and SciPy.
Use a fresh output directory. The archive includes a historical
uniform immersed field. The command solves the same mechanical job
with the fitted field at order 16.

.. code-block:: bash

   d=build/field-contract
   mkdir -p "$d"
   python3 -m zipfile -e docs/results/crossed-localization/inputs.zip "$d"
   cargo build --release --locked --offline --example solve_polynomial_native
   python3 scripts/solve_native.py --engine rust \
     --model "$d/feature.json" --job "$d/job.json" \
     --field certified-polynomial-q2-c0 --auto-continuity \
     --output "$d/fitted"

Inspect both traces at 12 by 12 interior Gauss stations on every
paired face. The script aligns oriented subfaces, checks the physical
points and evaluates each displacement derivative independently.
Run in the same shell.

.. code-block:: bash

   PYTHONPATH=scripts python3 - "$d" <<'PY'
   import json
   import sys
   from pathlib import Path
   import numpy as np
   from native_analysis.traction_jump import measure
   from native_analysis.sample_nodal_fields import evaluate

   d = Path(sys.argv[1])
   body = json.loads((d / "feature.json").read_text())["body"]
   job = json.loads((d / "job.json").read_text())
   r = json.loads((d / "fitted/result.json").read_text())
   assert r["field_basis"] == "polynomial_Q2_selective_C1"
   parents = {p["id"]: p for p in body["parents"]}
   g = (np.polynomial.legendre.leggauss(6)[0] + 1) / 2
   count = 0
   for c in r["sampled_cells"]:
       p = parents[c["native_parent_id"]]
       _, _, _, jac = evaluate(p, c, g, job["material"], stresses=True, trace=True)
       det = np.linalg.det(jac)
       assert np.isfinite(det).all() and (det > 0).all()
       count += det.size
   print("interior diagnostic points", count)
   print("assembly panels and points", r["volume_integration_subcells"],
         r["volume_quadrature_points"])
   pairs = measure(body, r, job["material"], order=12)["faces"]
   print("q, free DOFs, residual", r["q"], r["free_dofs"], r["relative_residual"])
   print("all, C1, C0", len(pairs), r["c1_faces"], r["c0_only_faces"])
   print("between parents, C1", sum(p["between_parents"] for p in pairs),
         r["c1_interparent_faces"])
   smooth = {tuple(sorted((tuple(k[:3]), tuple(k[3:]))))
             for k in r["c1_cell_pairs"]}
   inter = [p for p in pairs if p["between_parents"]]
   for tag in [True, False]:
       group = [p for p in inter
                if (tuple(sorted((p["first"], p["second"]))) in smooth) == tag]
       print("C1 enforced, count, max VM gap (MPa)", tag, len(group),
             max(p["vm_jump_mpa"] for p in group))
   peak = max(pairs, key=lambda p: p["vm_jump_mpa"])
   print("two face keys, jump in MPa", peak["first"], peak["second"],
         peak["vm_jump_mpa"])
   print("largest displacement gap in mm", max(p["max_u_jump_mm"] for p in pairs))
   PY

At `ae67954d <https://github.com/jeffwitz/SolidCraftTrivariate/commit/ae67954d0d037ea4bca716c88f32a88b5a94d398>`_
this gives 1,258 face pairs, of which 761 are C¹. Among the 530
pairs between distinct parents, 164 are C¹. The largest sampled von
Mises gap on those 164 smooth joins is about 0.0000011 MPa.
The finite-precision probe reports a small nonzero value even there.
The largest sampled
displacement gap is below 10⁻¹⁷ mm. The largest sampled difference
in von Mises stress is about **71,587 MPa** on the fitted polynomial
trial. This is a failure diagnostic. The face keys are local to the
replay and cannot identify design entities after a new partition.

Read the two sides at one station
-----------------------------------

The screen finds cell 549 on its upper first-parameter face and cell
569 on its lower first-parameter face. Both use the same local tangent
ordering. Take the last and seventh Gauss abscissae of the 12-point
rule on the unit interval, respectively. Their common physical point
is approximately (20.749158, 7.879993329, 49.125283063) mm. Do not
round the parameters before evaluation.

.. code-block:: bash

   PYTHONPATH=scripts python3 - "$d" <<'PY'
   import json
   import sys
   from pathlib import Path
   import numpy as np
   from native_analysis.sample_nodal_fields import evaluate

   d = Path(sys.argv[1])
   b = json.loads((d / "feature.json").read_text())["body"]
   mat = json.loads((d / "job.json").read_text())["material"]
   r = json.loads((d / "fitted/result.json").read_text())
   parents = {p["id"]: p for p in b["parents"]}
   g = (np.polynomial.legendre.leggauss(12)[0] + 1) / 2
   sides = []
   for index, end in [(549, 1), (569, 0)]:
       c = r["sampled_cells"][index]
       p = parents[c["native_parent_id"]]
       xi = np.array([[end, g[-1], g[6]]])
       x, u, s, jac = evaluate(p, c, xi, mat, stresses=True,
                               point_cloud=True, trace=True)
       dev = s[0] - np.trace(s[0]) * np.eye(3) / 3
       print("det J and condition number", np.linalg.det(jac[0]),
             np.linalg.cond(jac[0]))
       print(index, x[0], np.sqrt(1.5) * np.linalg.norm(dev))
       sides.append((x, u))
   for left, right in zip(*sides):
       np.testing.assert_allclose(left, right, rtol=0, atol=1e-10)
   PY

The ratios of largest to smallest singular value are about 10,757,000
and 16.1 in the two unit-cell frames. Both determinants are positive.
The one-sided values are about 71,589 and 1.38 MPa. This check is on
the polynomial field. The rational trials have their own coefficients.
For the matrices, boundary checks and field-specific limitations, see
the `physical profile <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/physical-grid.md>`_
and `selective fitted profile <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/automatic-q2-continuity.md>`_.

.. _replot-fields:

Replot the same stations without solving
------------------------------------------

The `display archive <https://github.com/jeffwitz/SolidCraftTrivariate/tree/main/docs/reviews/field-contract>`_
contains the numerical values behind the sections and the seam.
It is small enough to use without a volume mesh. Run from the repository
root with Python 3, NumPy, SciPy and Matplotlib.

.. code-block:: bash

   PYTHONPATH=scripts:scripts/experiments MPLBACKEND=Agg \
     python3 scripts/experiments/crossed_localization/field_maps.py \
     docs/reviews/field-contract/stress-views.npz.xz \
     --images build/field-contract/figures

The separate ``field-pilots.png`` image shows two unaccepted fitted
initial vectors for diagnosis. See :ref:`chart-thb-trial` before using it.

The script also evaluates the archived transverse THB field at the four
tip windows. No stress smoothing, FEM solve or adaptive marking runs.
The section samples are stored to 0.0001 MPa, the face samples to
0.00001 MPa. Full raster maxima keep their original precision. Use the original fields for derivative or convergence
checks. For a table of matched values in the first section, run

.. code-block:: bash

   PYTHONPATH=scripts:scripts/experiments:scripts/experiments/crossed_localization \
     python3 - <<'PY'
   from pathlib import Path
   import numpy as np
   from field_maps import rasters

   path = Path("docs/reviews/field-contract/stress-views.npz.xz")
   cut = rasters(path)["section0"]
   row, col = np.unravel_index(np.nanargmax(cut["f"]), cut["f"].shape)
   print("FEM station (mm)", cut["x"][col], cut["y"], cut["z"][row])
   for key in ["f", "native", "enriched", "polynomial", "q", "adaptive"]:
       print(key, cut[key][row, col], "MPa")
   PY

This reads every field at the **FEM station**. The rings in the
section plots locate each field's own largest sampled value. The
offset profiles in the reference follow a different set of points.
