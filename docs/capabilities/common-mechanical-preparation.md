# Preparing C0 mechanical jobs for external engines

Kind: Capability (in development).

A full-side tensor NURBS export has explicit patch ordinals and oriented
interfaces. The source of boundary conditions is a solidcraft_mechanical_job_v1
file with semantic feature selectors and optional coordinate planes. On a
fixed mesh, scripts/native_analysis/resolve_job.py maps those selectors to
external patch sides. A coordinate plane uses all homogeneous face controls;
on a positive-weight spline this is an exact sufficient test. The result
carries the SHA-256 of the job. Empty selections and partial design regions
are refused. This adapter does not establish Jacobian regularity, validate
the field basis or identify DOFs by physical proximity.

The Rust solve-job implementation audits its supported block model before
building the field space. A conforming boundary view alone is insufficient
for that audit. Geometry export, assembly and cross-engine field comparison
have distinct acceptance criteria.

## Inspecting a comparison

Given a Rust Q2 result, an external result in patch-local w-fast order, and
its matching ordered cell manifest, run:

    python3 scripts/native_analysis/export_compared_fields.py \
      rust.json external.json source-manifest.json fields --cli /path/to/solidcraft-trivariate

The three VTU files sample identical chart coordinates. Each patch keeps its
own stress traces at interfaces. Displacement and Cauchy stress differences
are evaluated from the difference of the solution coefficients using the
common linear material law. On the difference field, von Mises means the
equivalent stress of the difference tensor. Displacements are in mm and
stresses in MPa. Deformed positions use unit amplification.
