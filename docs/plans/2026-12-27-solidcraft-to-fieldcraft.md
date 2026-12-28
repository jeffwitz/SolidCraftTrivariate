# Capability · One editable part from SolidCraft to FieldCraft

Working plan for review on 7a86339f1. Owner decisions and validation
gates remain in force. No route change. Keep the free-end
[blocker](https://github.com/jeffwitz/SolidCraftTrivariate/blob/f48cc879f/docs/blockers/2026-12-26-free-end.md),
its failed gates and the refusal. Pause new fillet stress experiments
and refinement tuning. Require a separate full T3 before integrating
the optional cubic field and indicator.

## First vertical slice

Use an ordinary counterbored plate, already constructed by the candidate.
Start from an active SolidCraft history. Build, audit against the host,
export STEP, clamp the underside and pressurize a selected annular
seat. Check the resulting force against pressure times the actual seat
area. Display the solution in FieldCraft. Change a diameter, recompute
and check geometry, load area, force and displacement again. Lose a
selection explicitly if lineage is ambiguous. A stale result must never
stand for the edited part. No hand-authored recipe or file transfer.
Repeat the full installed workflow on the other two mechanics fixtures.

## Acceptance sequence

1. **Closed line and circular-arc outlines.** One mechanism for convex
   and concave stock, additions, blind cuts and through cuts. Preserve
   source entities. Use the existing declared local relative allowance
   where authorized, else refuse. Keep exact and moved counts separate.
   On the 21 public cases, require 19 vertical builds and two explicit
   transverse refusals. Verify valid single solids and zero measured
   material difference in both directions against an independent model
   of the declared geometry. Recheck all 131 earlier successes. Have
   the reviewer freeze a new 100-part rounded draw before delivery.
   Require at least 85 successes, zero wrong solids and at least 90%
   of built parts under 10 seconds. Freeze hardware, build profile,
   timing boundaries and concurrency first. Report all refusal times too.
2. **Real boundary conditions.** Apply clamps and uniform normal pressure
   to persistent design faces on the cubic field. Reject internal cuts.
   Check counterbored_plate, flange_6_holes and rounded_pocket_blind
   separately. Freeze face identities, edit, material, probes and energy
   definition before solves. Require relative resultant imbalance at
   most 1e-8, energy and vector displacement errors at most 0.5% each,
   and independent FEM change at most 0.5% for both on the two finest
   meshes. Unstable references are indeterminate. No sharp-edge stress
   qualification. Fixture-specific loading stays outside production.
3. **Installed applications.** Record the first vertical slice on all
   three parts. Check both versions against the corresponding host
   geometry before solving. Preserve selected face identity or explain
   any loss. A native refusal leaves prior state intact.
4. **Laboratory evaluation.** Reserve eight slots within the requested
   five to ten. The owner or independent custodian selects and retains
   the histories before development. No identities, descriptions, files
   or dimensions enter the development set. Use a separate population
   for any feature census used in prioritization. Run the held-out set
   once after freezing the release candidate and record every refusal.

Only then consider switching defaults. Retain every path still needed
for internal recipes, general splines or otherwise unserved models.

## Baseline for debugging

Source archive Une_piece_de_bout_en_bout_pour_Astra.zip, SHA-256
3e09b3a8b236b5314ad4ceefeaffa033bf2d074401382ae0912ebfc09cf89f91.
Run cargo build --locked --offline --profile iter --example wide_columns
then python3 run_cases.py with the absolute path to the executable
and a fresh output directory. The supplied script prints expected
volumes. It performs no material comparison.

Local replay using 370835dcb with identical src, examples and Cargo.toml
to 7a86339f1 reproduced the supplied decisions. Four of four sharp
cases and three of fifteen rounded cases built. Both transverse
cases refused. FreeCAD read one valid solid per successful STEP.
The maximum absolute volume difference to the listed values was
2.16e-6 mm³ or less. This is a volume check only.

Seven rounded refusals exhaust the curved skeleton span budget, two
reach an irrational event, two fail sketch intake and one reports
nonmanifold material continuation. Inspect the first rejected
subdivision witness, compare equivalent primitive and sketch inputs,
and track the source wall through the arrangement. A budget message
alone does not identify a cause. Keep D8 and the two-approach stop rule.
