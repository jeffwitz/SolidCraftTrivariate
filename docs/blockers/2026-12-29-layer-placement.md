# Layer placement after a topological cut

The owner wants one hexahedral mechanism for bevels and rounds, with
no per-part fallback. The first Rust planner stopped at incidence. This
note records why connecting it directly to the host would be premature.

The review input was Constructeur_unique_pour_Astra.zip, SHA-256
`0e8f286c82ac37be18570d86f1462922c8eafba3145d521e1eaa0abfe8c6e3f0`.
The supplied Python program uses finite differences, chooses an
orientation from the median sign and integrates unsigned volumes.
These diagnostics can detect a fold but cannot prove that none exists.

| Check | Observation | Consequence |
|---|---|---|
| Two pockets of unequal depth | A global cut replaces 17 inner faces with 9. The sampled scaled minimum falls from 0.224 to 0.148 | Count and quality are different objectives |
| L-shaped pocket | The inserted sharp layer already folds before surface placement. A trial constrained move of shared vertices in the tangent spaces of their incident planes removes the sampled inversions | Keep this as a placement experiment. The previous working path stays available |
| Complete rib foot | Local extension can intersect itself. The global cut gives a separating sheet but the inner layer folds. Constrained movement repairs the sharp corner samples, then two sampled cells still invert on the finished solid | The final surface must enter the placement constraints |
| Terminations on a continuing support | Opposite turns at the end in both reviewed examples | Refuse pending a runout proof |
| Three bevels at a corner | Three landing creases require a compatible vertex arrangement | The topology for a centred spherical cap cannot authorise this bevel |

For the experimental repair, minimise squared movement in units of the
shortest incident edge, restricting each surface vertex to its incident
planes. Require corner determinants divided by the original products of
edge lengths to exceed a common fraction of their median. This is a
candidate generator only. It has no production tolerance.

In the external replay, replacing the sheet decision with Rust and
checking the inserted cell vertex sets retained the prototype's 32
sampled successes. The rest of the deformation was still Python. The
first plain Python replay timed out on a sequential job. Memoising
identical parameter evaluations allowed the hybrid replay to finish.
Four cases only completed after grouping operations in that replay.
The command history must not be silently reordered. For a test with
one pocket and one outer round the supplied quadrature gave
35208.167549 mm³. Changing from six to twelve points per direction gave
35208.200591 mm³ against 35208.200593 mm³ from adaptive OCCT integration
of the SolidCraft STEP. Volume agreement does not certify local shape.

The next general step is to fit the shared boundary and establish
feasibility on the **finished** spans. Reject a candidate with a failed
trace, deviation, orientation or coverage check. Retain the five
negative examples and the order of the CAD operations. There is no
request for a tolerance change, a new schema or an owner exception.
FieldCraft integration and removal of prior constructors are deferred.

## Native follow-up on planar supports

The temporary Rust geometry now passes the exact trace and closed-span
regularity checks on the two formerly folded examples above. The
placement proposal includes the actual profile knots before moving
free vertices. Both STEP comparisons gave a single valid solid and
zero measured difference in each direction using OCCT. These are
independent regression diagnostics, not a proof of global coverage.
No median-sign orientation or unsigned Jacobian enters the Rust gate.
The next changes added translated circular supports, separate spherical
tiles for trihedral joints, fresh selections on the changed body and
a separation check for edits on the same sharp operand.

## Replay of the supplied operations

The Rust driver used supplied public selections resolved on the sharp
view and a separate witness driver for later operations. Seven histories
had two edits. Four required new selections, three had separated influence
regions. On this engineering replay, the 32 previously constructed cases
and the two formerly folded cases all produced one OCCT-valid STEP solid
with both measured Boolean differences zero. The other three refusals
were the two mixed-turn runouts and the triple bevel. No blind or
mechanical result is implied. The witness driver cannot substitute for
persistent name verification. End-to-end host replay is a separate gate.

## Named history replay

Replaced the witness driver with SolidCraft 0.63 timeline exports from
all 37 supplied scripts. For each, split the terminal finishes, build
the sharp prefix with `Construction::plan`, then call
`FloorRound::analysis_layers` in the same frame with a 4096-cell budget.
The driver contains no edge indices and does not retry edited histories.
For comparison use the STEP from the original full script, without the
spline candidate. Check both shapes with OCCT, count the solids, then
run and validate both Boolean cuts and integrate their volumes.

All 32 examples constructed by the supplied prototype, plus the L pocket
and complete rib foot, again yielded one valid solid and zero measured
difference both ways. The two mixed-turn terminations and the triple
bevel still refuse. The exact trace and Jacobian certificates are local.
A successful STEP comparison does not imply a bound on local deviation
for arbitrary inputs. In particular this is a public engineering replay,
not a new coverage claim. The optional paired engine trial must still
verify the live host and selected faces independently. Retain all earlier
operators pending equivalent support for their full domains.

## Follow-up on the same histories

The original incidence-only warning and the 34 successful exports
above refer to the earlier implementation. The layer and station
work described in [the active contract](../capabilities/edge-layers.md)
now handles both mixed-turn terminations and the triple bevel.
The named placement and the default timeline each admit all 37
supplied histories. OCCT 7.6 found a single valid solid and zero
material difference in both directions for each default output.
The legacy three-chamfer interpretation with a separate end plane did
remove additional material. Retain the explicit cap operation for
callers requesting it, never infer it from three incident bevels.
The previous compact and general rolling capabilities remain available.

The default companion contains the transient cells and reports its
map regularity. Only the paired analysis engine can qualify the actual
study after comparing the shape and the loaded and constrained regions.
A singular vertex that is not one of the checked runout contacts still
fails. These engineering checks do not certify a general global inverse
or a stress maximum at a singularity.
