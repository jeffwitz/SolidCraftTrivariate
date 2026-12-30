# Capability · Reopen embedded studies through the public FieldCraft CLI

## Inputs and operation

A local, trusted executable from the paired FieldCraft fork must support
`run --results`. A transported `.fc` must include its editable SolidCraft
document with a single local filename, a digest and an internal title.
The drawing may have been renamed. Its original title may differ from
the file stem. Each step must request an IGA solve with positive work.

[The command recipe](../../benchmarks/fem-reference-parts/README.md#replay-the-saved-projects-with-a-fieldcraft-installation)
passes two fixed commands in a new temporary directory. The script opens
only a private copy of the saved study. No path to an adjacent SolidCraft
file, solver settings or stored solution is passed. The CLI may warn that
it opened the embedded drawing. It reports the document title from
`document.json`. Check this independently from the filename and digest.
The helper returns the same Solve payload used by the benchmark driver.
It does not change the host, either model, an exported field or the solver.

## Refusals and scope

Reject ambiguous archives, paths outside the simple filename contract,
damaged or missing data, an unsuccessful command, an unexpected title
or path, a stale set or reference, incomplete replies and failed steps.
The single-study call also checks the ordered step identities against the saved model.
It does not compare the solution to a reference. The archive
runner additionally checks the full ordered step list, its stored method
and grid, a change in material volume on edit, positive work and travel,
and finite balanced three-component forces. It records the hashes of
the paired executable and project. The original cases retain the same
unknown counts and relative comparison limit of `1e-5` for the rounded
benchmark values. Volumes and reactions retain their existing checks.
Changed versions are available for [inspection](../results/public-fem-replay/README.md).

The CAD controls, topology, map regularity diagnostics and field profile
belong to the selected build. This command makes no additional decision
about geometry, singular sets or stress. It does not activate the
experimental height-step profile. Analysis requires a compatible build.

## Checks

`make check-fem-reference-parts` runs the transport tests without an
installed solver. They vary filenames and internal titles in 50 seeded
examples, place an unrelated drawing beside the study, and pass all
18 archived projects through the adapter using previously recorded
Solve replies. Negative cases exercise malformed paths and embedded
data, a failed process, incomplete commands, stale selections, changed
methods and nonfinite values. These test doubles make no numerical
prediction. Use `make replay-saved-studies` with the actual CLI to
exercise the two revisions in all nine cases.
