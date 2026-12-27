# Capability · FieldCraft solver integration review

Use a thin, isolated development fork to prove the workflow. Keep the
solver and its native assembly in SolidCraftTrivariate. FieldCraft owns
the analysis model, user actions, units and presentation. Reuse shared
result infrastructure with explicit method identity. No desktop
replacement, default change or external submission in this review.

## Snapshot and boundary

The supplied FieldCraft_IGA_pour_Astra.zip has SHA-256
bf57b6552294a4210c7f89ded41d61ea0b1f1a2072d75297507d52e471aad7b4.
The solver patch for 744b0297e applies on fcb99f0fc. The FieldCraft
patch applies at [e0652cf](https://github.com/tangency-labs/fieldcraft/tree/e0652cf6600aae9d15968ca96b55195b5d4fd43e)
(workspace version 0.11.0). It changes 13 existing files, adding 74
lines and removing 10. Four new files include an example. The lock
update is missing. Applying the same patch to our older 0.10.1-based
desktop sources fails. Keep those binaries and their local postprocessing
changes available separately. Inventory those changes before any upgrade.

FieldCraft contributors, MIT OR Apache-2.0. Preserve LICENSE-MIT,
LICENSE-APACHE, NOTICE and the dependency notices if distributing a
build. This review redistributes no upstream source. The upstream
[architecture](https://github.com/tangency-labs/fieldcraft/blob/e0652cf6600aae9d15968ca96b55195b5d4fd43e/docs/architecture.md#L88-L89)
excludes plugin loading. Isolate the dependency, adapter and UI changes
in separate commits. Pin the solver revision for a reproducible build.
The prototype's sibling checkout path is a development convenience.

## Local feasibility check

The supplied patches were tested in isolated sibling source trees.
After applying the solver patch, `cargo test --release --locked --offline`
in tools/column-elasticity passed all 12 existing solver tests.
One temporary library caller exercised the first public disk from
[the shoulder controls](../results/pressure-shoulder/protocol.md).
It called Volumes::build on the exported history and checked zero
moved contacts. The exposed operation lists selected the eight bottom
caps of feature-1 and four upper caps of feature-3. Use 70,000 MPa,
Poisson ratio 0.33, 4 mm spacing and joint grading. The traction vector
was (30, 0, −100) N divided by the known annular area in square mm,
π (6² − 3²). Applied components and summed reactions agreed with the
input and its opposite within 1e-8 N. A field query at a loaded cap
returned finite displacement and stress components. This checks the
Rust library only. It bypasses the proposed FieldCraft area and
selection code. Neither the engine nor the GUI was built here.

## First acceptance · explicit static command

* One native body, complete horizontal named faces, full clamps, linear
  isotropic elasticity and static surface loads only. Honor the model's
  units. Refuse missing history, unresolved placements and stale results.
* The supplied adapter tests one interior point, height and normal per
  cap. Use persistent identity or verified design lineage to select
  candidates first. Check each group, including clamps, for complete and
  unambiguous coverage. Reject double ownership. A resultant alone cannot
  distinguish equal seats or detect canceling errors. Verify the whole
  native body against the active design before solving, including volume,
  bounds and boundary distances. Keep moved geometry out of this pilot.
* Normalize each prescribed total force with the loaded native area from
  the same load integration used by the solver. Check force and moment
  per group. Do not renormalize pressure or specified traction. Retain the
  global reaction check. The host tessellation is for display.
* The current UI patch only marks a long command in files.rs. Include
  the IGA command in the solve reply handling in reply.rs. Label reactions
  and results as IGA. Keep the full field, visibly flag sharp re-entrant
  peaks as unqualified, and clear stale displays on edits.
* One desktop scenario on the public plate. Select the underside and one
  seat, solve through the form, inspect the deformation, reaction and a
  probe, edit the diameter and recompute. Refuse a lost selection.
  Check the existing 1 MPa load against its changed annular area.

## Second acceptance · Solve respects the step

Proposed, subject to approval before changing persisted model fields.
Keep FEM for older static steps with no method. Persist the explicit
choice of FEM, grid or IGA and the method settings. Preserve coupled
temperature-displacement behavior. Validate requirements per step before
dispatch. The current [solve.run](https://github.com/tangency-labs/fieldcraft/blob/e0652cf6600aae9d15968ca96b55195b5d4fd43e/crates/engine/src/cmd/solve.rs#L294-L329)
selects solve.static and forwards only the step name. Its global element
requirements would also reject a valid unmeshed model. Support the same
method and settings from the button, command scripts and a reopened
project. No silent fallback when a method is missing or unsupported.

Use one save/reopen workflow, checking old-file FEM behavior and an
unmeshed IGA solve with the chosen settings. Verify result invalidation,
method labels and the same effective loads. Result persistence is a
separate capability. After this demonstration propose the smallest
maintainable integration upstream with owner authorization. Broader
faces, symmetry and gravity follow this first workflow.
