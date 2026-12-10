Compare rational displacement fields
====================================

FieldCraft is an independently solved rational Q2 elasticity example. The h0
comparison covers the assembled stiffness matrix, the load vector and the
solution. The h1 and h2 comparisons cover the solutions under refinement.
The h3 record contains a Rust result only. See the
`FieldCraft reports <https://github.com/jeffwitz/SolidCraftTrivariate/tree/0bb73ff6f77a67f2b8d3e4c2773b42c42cc69544/docs/results>`_.

Preparing a job
---------------

Set the material in MPa, the surface traction in MPa and each support's
constrained displacement components in a ``solidcraft_mechanical_job_v1``
file. Use the model's design feature identity and an optional coordinate
plane to select surfaces. The selector checks every control on a candidate
side. An empty selection or a partial side outside the supported analysis
class produces an error before assembly.

The optional external adapter accepts single-span charts of degree at most
two and elevates the geometry exactly to a temporary rational Q2 basis.
Whole-side interfaces carry the parameter permutation and direction.
Persistent model files are read-only. For the unrefined FieldCraft model,
the regular analysis space has ten patches, 171 scalar DOFs and 423 free
displacement DOFs after clamping.

Running and viewing both solutions
----------------------------------

Build the optional ``gismo_elasticity`` driver and the native executable.
With the two on PATH, run the common driver twice with the same model
and job, choosing distinct output directories:

.. code-block:: sh

   cargo build --release --locked --bin solidcraft-trivariate --example prepare_q2_body
   python3 scripts/solve_native.py --engine rust --cli target/release/solidcraft-trivariate \
     --model part.model.json --job job.json --output results/rust
   python3 scripts/solve_native.py --engine gismo --cli target/release/solidcraft-trivariate \
     --prepare-q2 target/release/examples/prepare_q2_body \
     --model part.model.json --job job.json --output results/gismo

For MFEM, build the optional serial driver under ``tools/mfem``. Use the
same input files and a separate output directory:

.. code-block:: sh

   python3 scripts/solve_native.py --engine mfem --cli target/release/solidcraft-trivariate \
     --prepare-q2 target/release/examples/prepare_q2_body --mfem /path/to/solve_nurbs \
     --model part.model.json --job job.json --output results/mfem

The FieldCraft bracket and replayed plate with a through cut have been
solved with all three engines. A finite-depth pocket with partial sides
requires a separately admissible analysis view.

The external executable assembles its own stiffness and load from the NURBS
geometry. When comparing fields, preserve the order of the analysis patches
and use the same material law in both evaluations. The comparison exporter
writes ParaView files for the two solutions and their coefficient difference.
The stress tensor remains discontinuous across C0 interfaces. For the
difference file, von Mises is evaluated on the difference tensor.
