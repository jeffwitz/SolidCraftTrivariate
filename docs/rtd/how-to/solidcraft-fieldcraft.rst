Run a native analysis and inspect it in FieldCraft
==================================================

For a **shared crossing** go to :ref:`linked-fitted-thb`. Without a
registered document, start with :doc:`../tutorials/crossing` and
:doc:`../tutorials/shared-study`. For a **linked pocket** use the ordinary
compact plugin below. The two profiles are not interchangeable. Check
:doc:`choose-route` if all you have is a STEP file or a result archive.

Ordinary compact studies
-------------------------

For an illustrated walkthrough follow :doc:`../tutorials/pocket-study`.

In SolidCraft's Simulation workspace, choose the native body, material,
support and traction faces. For certified boundary singularities select
Rust and automatic integration. Run the study and open Results on the
same revision. After editing geometry or loads, solve again.

For interactive cuts install the optional FieldCraft 0.10.1 adaptation
from the repository root with ``scripts/build_fieldcraft_post.sh``.
Restart the compact desktop launcher without explicit FieldCraft overrides.
In External Results select displacement magnitude, click Auto ×, then
Section X, Y or Z. Move the slider or flip the retained side. Probe a
visible face or cut. Original resets deformation and Off clears the plane.
See the `desktop reception <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/reviews/fieldcraft-post/README.md>`_.
Probes sample display data. For singular locations consult
:doc:`../reference/singular-maps`.

.. _linked-fitted-thb:

Recompute a crossed opening with fitted THB
-------------------------------------------

Use the **dedicated** SolidCraft plugin and patched FieldCraft 0.10.1 described
below. Neither a stock desktop nor opening a saved result archive by itself
starts this solver. Check that the editor says **IGA conforme · THB Q2 · sans
immersion** and offers L0 to L3. A grid or a subdivision count means you are
in a different study.

#. Open the saved native document in the dedicated profile. To change the
   **design**, use the SolidCraft operation table. Refresh the history if the
   table is empty. For the crossed example, change the lateral cut depth from
   40 to 39 mm and save a copy. The through opening belongs to the extrusion.
   The two chamfer setbacks must remain equal. With the shared profile,
   the first submission queues certification. Wait for the companion to
   prepare the revision, then **submit the same row and dimensions again**
   to apply it. If necessary reopen the row. The displayed design does not
   change while the companion is working. Do not start a second request or
   close SolidCraft during a build.
#. In Simulation use **Calculer · IGA THB**. The complete start cap is
   clamped. The uniform traction acts only on the remaining planar end cap.
   The pressure example uses E = 70,000 MPa, Poisson ratio 0.33 and traction
   (0, 0, −1) MPa. Use L0, Gauss 4 for a first check or L3, Gauss 6 for the
   refined field. Check **État**. The latter requires a large direct solve;
   leave the companion running. A refused build or solve is **not** retried
   on an immersed grid.
#. Choose **Résultats** and FieldCraft. Check the level, number of unknowns,
   energy and vertical reaction before inspecting stresses. The panel loads
   the actual inputs of this result, not a set of defaults. If the design or
   loading changed, submit a new solve from SolidCraft.
#. To try a **variant without changing the design**, edit the dimensions,
   material or traction in FieldCraft. **Aperçu 3D** previews geometry only.
   The visible contours still belong to the previous result. Choose
   **Calculer**, then **Afficher les résultats**. The new window uses its
   own input snapshot; no edit is written back to SolidCraft.

For the **shared** profile the CAD revision stores the complete NURBS
parents. The supported history is a rectangular extrusion with a through
cubic opening, a crossing blind cubic cut, an upper outer fillet and an
equal-setback chamfer on the **lateral** opening. The companion replays
this ordered definition as a check. It requires exact equality of every
extracted span with the certified map. Both the boundary and the THB
integration maps come from the **saved** parents. There is no separate
analysis atlas on disk. A study retains a snapshot of its input revision.
A STEP alone is insufficient. Neither the old bounded Rust reader nor the
stock plugin can edit this numeric range. The earlier unpaired THB profile
uses a separate atlas and must not be used to open a shared revision.

To change **only the radius**, edit the outer fillet row, not the two
setbacks. Enter the new radius in mm. Keep a copy of the previous revision.
Expect the original oriented layout or a refusal. The interior guide is
recovered on replay; do not set it to the new radius by hand. To see the
oriented comparison outside the editor use :doc:`../tutorials/crossing`.

This is a full recompilation on edit, not a local replacement guarantee.
Host checks include closure, volume, bounds and one witness per STEP patch.
The host view is not the exact integer lattice. See the
`scope and exchange bounds <https://github.com/jeffwitz/SolidCraftTrivariate/blob/main/docs/capabilities/canonical-crossing.md>`_
and :doc:`single native sweep path <prepare-sweep>`. A complete solve does
not certify a local stress maximum.

Install and reopen the fitted profile
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

On Linux, use SolidCraft with its CLI, the WebAssembly build prerequisites
(including ``WASM_TOOLS``), Python 3.11+ with NumPy, SciPy, gmpy2, VTK and cryptography,
and an LP64 MKL installation providing ``libmkl_rt.so.3``. Use Python with
assertions enabled. Set ``MKLROOT`` and use the same Python environment for
both launchers. From the repository root, build the patched viewer and a
separate plugin package. The example uses explicit guest ceilings for long
native edits in this profile only; these are not mechanical solver limits.

.. code-block:: bash

   set -e
   export LD_LIBRARY_PATH="$MKLROOT/lib:${LD_LIBRARY_PATH:-}"
   export MKL_THREADING_LAYER=GNU OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=1
   cargo fetch --locked
   cargo fetch --locked --manifest-path plugins/solidcraft-trivariate/Cargo.toml
   cargo build --release --locked --offline --bin solidcraft-trivariate --example fieldcraft_variant
   bash scripts/build_fieldcraft_post.sh
   profile="$PWD/build/crossed-shared"
   mkdir -p build && mkdir "$profile" && mkdir "$profile/companion"
   reader="$PWD/scripts/canonical_crossing.py"
   export SCT_CROSSING_SIGNING_KEY="$profile/private.key"
   export SCT_CROSSING_PUBLIC_KEY=$("$reader" key "$SCT_CROSSING_SIGNING_KEY" --create)
   test -n "$SCT_CROSSING_PUBLIC_KEY"
   bash scripts/headless_plugin/build.sh "$profile"
   python3 scripts/headless_plugin/empty_document.py "$profile/empty.sc"
   python3 scripts/package_solidcraft_plugin.py "$profile/stage/solidcraft-trivariate" \
       "$profile/fitted" --guest-ms 300000 --fuel 1000000000000 --fitted-thb
   export RUNOP_LIMITS="$profile/limits.json"
   printf '%s\n' '{"max_deadline_ms":300000,"max_fuel":1000000000000}' > "$RUNOP_LIMITS"

Use a fresh profile. Create the private key **once**, outside the companion
folder. Never transfer it. When rebuilding the guest in the same profile,
read the public key with the same command **without** ``--create``. The
private key path must be set at launch. A different public key requires a
matched plugin build and registration of the revisions with that profile.

Copy the document to the profile and its matching ``native-UUID-DIGEST.json``
file to ``$profile/companion``, preserving the sidecar name. Set ``part``
and ``native`` to the two absolute paths. For an **already compiled**
document transferred to this machine, register the local projection:

.. code-block:: bash

   "$reader" register "$native" --key "$SCT_CROSSING_SIGNING_KEY"

For an **old bounded revision instead**, migrate the copy with the original
Rust CLI first. Use a new output name. The CLI plugin checks the previous
import and the new revision. It never uses the imported surface as input to
the builder. Audit before distributing a saved copy.

.. code-block:: bash

   "$reader" migrate "$native" --key "$SCT_CROSSING_SIGNING_KEY" \
       --kernel "$PWD/target/release/solidcraft-trivariate"
   python3 scripts/headless_plugin/shared_crossing.py "$profile" "$part" "$profile/shared.sc"
   part="$profile/shared.sc"

For either path, verify the saved result and launch the matched pair:

.. code-block:: bash

   python3 scripts/check_native_feature_document.py "$part" \
       --companion "$profile/companion" --kernel "$reader"
   python3 scripts/solidcraft_compact_desktop.py "$profile"/fitted/*.zip "$part" \
       --profile "$profile" --plugin-limits "$profile/limits.json" \
       --trivariate-cli "$PWD/target/release/solidcraft-trivariate" --fitted-thb

To reopen only the last completed result for the **saved document and
selected study**, use the first command below. To start a new detached
study with no result, use the second. For a detached run, use
``--open-fitted RUN_FOLDER`` with its original directory, not the VTU.

.. code-block:: bash

   python3 scripts/fieldcraft_study.py --open-current "$profile" "$part"
   SCT_COMPANION="$profile/companion" python3 scripts/fieldcraft_study.py --fitted-thb "$part"


Historical bracket workflow (0.48.1)
-------------------------------------

Use the Linux x86-64 workstation bundle from the
`plugin workflow <https://github.com/jeffwitz/SolidCraftTrivariate/actions/workflows/solidcraft-trivariate-plugin.yml>`_.
Extract the tarball, enter its directory and launch the included version:

.. code-block:: sh

   python3 scripts/solidcraft_compact_desktop.py ./solidcraft-trivariate-0.5.0.zip

Install SolidCraft 0.48.1 and FieldCraft 0.8.1 on the workstation. The launcher
looks for both the FieldCraft desktop and CLI. For an extracted installation
pass the executable paths with ``--fieldcraft`` and ``--fieldcraft-cli``.
A workstation without FieldCraft can still use the CAD commands.

Choose the domain and job
-------------------------

Open **FieldCraft IGA Bridge Status** in the plugin commands. When it reports
ready, choose **Solve and Display IGA Field**. Check the recipe and job names
before submitting. These are files in the approved companion folder; the
request captures their contents. Use the supplied bracket case first. For a
new case, provide a complete trivariate recipe and a mechanical job whose
boundary selections actually exist on that model.

Inspect the result
------------------

FieldCraft opens the result archive. Select the solved step and request
**Contours** for displacement magnitude or von Mises stress. Use **Deformed
Shape** to inspect the direction of deflection. An automatic deformation
scale amplifies the motion for display. For values in physical units, read
the contour legend or export the field. Keep the original mechanical result
JSON for reactions, residual and energy. See :doc:`../reference/fieldcraft-plugin`.

.. figure:: fieldcraft-displacement.png
   :alt: FieldCraft Results workspace showing the bracket, the displacement legend in mm, and the IGA step.
   :width: 85%

   Displacement magnitude on the undeformed bracket, from 0 mm (blue) to
   0.13814 mm (red). FieldCraft 0.8.1 drew this view after reopening the
   sample archive in a desktop window. The Results panel at the right selects
   the step, component and deformation scale. Four subdivisions per chart direction give 640 display
   hexahedra; the native analysis still has ten charts.

Find the files for a run
------------------------

The default profile is ``build/compact-solidcraft`` under the kit. If you use
``--profile``, open that directory instead. Read
``companion/fieldcraft-analysis-status.json`` for the archive path and input
hashes. The launcher gives each request its own directory under
``companion/results/``, including repeated runs with the same case name.
The native result ends in ``.result.json``; the sampled native field ends in
``.field.vtu``. The ``.manifest.json`` records units, sample density,
field readback errors and checksums. Open the ``.fieldcraft`` file again to
inspect the same result after closing the desktop.

The complete reference run, with the installable kit and the original window
capture, is available in the `qualified workflow artifacts
<https://github.com/jeffwitz/SolidCraftTrivariate/actions/runs/46067535896>`_.

If the operation stops
----------------------

* **Unavailable**: verify that both FieldCraft executables and the native
  solver are available to the launcher. Start the compact launcher after
  installing or moving the applications.
* **Missing recipe or job**: use filenames relative to the approved companion
  directory of the profile you launched. A desktop opened by another launcher
  can have a different profile.
* **Support or load selection rejected**: compare feature names and plane
  coordinates with the constructed model's design faces. A face selected on
  the screen does not automatically define a mechanical boundary condition.
* **Unchanged result after editing the CAD body**: identify the complete
  updated trivariate recipe, update its job and submit a new named case.
