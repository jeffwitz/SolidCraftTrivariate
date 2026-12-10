# Preparing C0 mechanical jobs for external engines

Kind: Capability.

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

## Running an engine

Build the optional analysis adapter and the native CLI with
`cargo build --release --locked --bin solidcraft-trivariate --example prepare_q2_body`.
With the separately built G+Smo elasticity executable on PATH, use:

    python3 scripts/solve_native.py --engine gismo --model part.model.json \
      --job material-and-loads.json --output results/gismo \
      --cli target/release/solidcraft-trivariate \
      --prepare-q2 target/release/examples/prepare_q2_body

Use `--engine rust` and a new output directory to solve the same audited
block model and job in Rust. The external adapter degree-elevates single
spans exactly before numerical XML export and requires complete interfaces.
An existing output directory is refused. The command log records each return
code. The optional MFEM driver additionally needs its separate adapter and
serial executable. Integrated solver qualifications are indexed in [project status](../STATUS.md).

## Source intervals on straight extruded sides

An exact restriction on a derived face must carry the correct subinterval
of the generating sketch curve. If both tangents of the parent face
are affine translations, a straight lateral sketch trace can still be
identified from native extrusion lineage. The lateral face must reference
the source-domain entity, and the same parent and operation must carry two
distinct, opposed, complete cap sides identifying the extrusion axis.
The other tangent is the source axis. Admission uses exact data and does
not add a geometric tolerance. A side with insufficient lineage still
requires an explicit source parameter axis in this ambiguous case.

This only identifies metadata in an exact, temporary cell restriction.
The subsequent topology, closed-shell and mechanical regularity checks
still apply. See the [pocket history regressions](../reviews/pocket-source-domain/README.md).

The [three-engine regular pocket reception](../reviews/regular-pocket-three-engines/README.md)
uses these restrictions on an actual nine-parent blind-pocket history.
All solvers assemble the same rational Q2 field on 34 derived cells.
