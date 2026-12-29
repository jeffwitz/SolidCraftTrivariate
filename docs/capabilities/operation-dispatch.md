# Capability · Construction from stock and tool operations

`solidcraft_columns::Construction::plan` is the shared entry point for
placed SolidCraft timelines. A caller that has already extracted the
terminal edge operations uses `from_operations`. Keep the ordered operands,
including their original feature IDs, until construction succeeds. Candidate
construction never edits the input, inserts a STEP or substitutes a B-rep.

## Selection by geometry

| Predicate | Constructor | Output or limit |
|---|---|---|
| Common signed Cartesian axis | [Placed columns](solidcraft-column-timeline.md) | Preserve local tool order. Apply admitted terminal edge edits before returning to the world frame. |
| Two directions with a clear interior stock section | [Separated sweeps](solidcraft-column-timeline.md#two-separated-sweep-directions) | Build each half and remove the artificial caps by exact trace restrictions. |
| Isolated through cylinders on perpendicular intersecting axes, identical radii | [Exact orthogonal bore partition](../steinmetz.md) | Restore world coordinates from the common primitive rational grid. Carry the original certified incidences and wall ownership. |
| Two perpendicular cylindrical cuts with overlapping, distinct projection ends | [Synchronized sweep difference](transverse-profile-cut.md#crossing-mixed-nurbs-sweeps) | Convert both circles to rational loops. Use the same ordered graph constructor as for the closed spline pair. |
| Rectangular native section with a through closed contour and an attached transverse profile | [Native transverse edit](transverse-profile-cut.md) | Reuse the profile events and material partition. The [mixed analysis atlas](mixed-sweep.md) shares events and keeps its own basis and volume representation. |

The last row enters through the existing native sketch API. A timeline
without those sketch operands cannot recreate them. The historical signed
desktop analysis and the current native FieldCraft solver are distinct.
Neither client infers a recipe from a tessellation.

The strict export requests an undisplaced body. FieldCraft can apply its
existing analysis seams in the single frame. A spatial plan already owns
its complete world-space trivariate complex. The public route label and
optional exact fraction `profile_bound_mm` accompany construction. Null
means no synchronized graph bound applies. It makes no statement about
the error of other operations.

## Spatial admission and certification

Require one rectangular stock, distinct operations on one body, two
signed Cartesian cutter directions, and contour extents strictly inside
the stock in the radial directions. At least one cutter must pass through
the stock. A blind cutter must enter an end plane and extend past the far
wall of the through cylinder. Axis order and entry side determine a
right-handed frame. Reversing two through commands must not change the
choice of frame. In the through case complement the two removed intervals
and take their product at every station. There is no residual floor.

The exact partition retains its original arithmetic and guard limits.
For distinct projected ends use the smaller of APPROX and COLUMN_RELATIVE
times the smaller tool radius. Normalize before graph fitting and invert the
similarity in homogeneous coordinates. Each fitted source coordinate has a
whole-span Bernstein enclosure within half the reported profile bound on
the admitted input. This does **not** bound motion of a near-tangent seam,
a volume error or a stress error. Check complete boundary tiling and exact
oriented trace agreement on the resulting body. Keep geometric construction,
map regularity and analysis admission separate. FieldCraft must additionally
check host agreement, face coverage, Jacobian admissibility and the load
integrals on the actual solve.

Refuse missing history, unknown operations, coincident projection ends
outside the exact contract, unproved enclosures or traces, arithmetic
overflow, two blind crossing floors, exterior breakouts, oblique axes,
unresolved face fragments and mixed-frame terminal finishes. An explicit
request for the original separated-only constructor still requires its
separator. Existing accepted operands keep their original path.

## Regression gates

* `cargo test --locked --offline --test tool_intake` exercises the public
  histories, near misses, STEP, owner sets and 50 seeded translated,
  cyclically rotated, scaled, reordered and reversed cylinder pairs.
  T2 checks the named cases. The full Rust suite includes the generator.
* `cargo test --test mixed_sweep through_rounded` checks material with a
  rounded perimeter and a through opening against the original area integral.
* T3 Python rebuilds `mixed_moments` and runs
  `tests/references/verify_crossing_replay.py` against the archived sketches
  and job, discarding the cached body. It checks both historical field spaces,
  both grids, both perimeter variants and equilibrium at full depth. Only
  the original depth has a frozen energy and unknown count.
* T4 runs `cargo test --locked --release --test paired_splines` in
  `tools/column-elasticity` to exercise the native Rust solver directly
  on the sketch pair. End pressure and a fixed opposite end are separate
  from the historical job. The FieldCraft engine runs `iga_native_crossing_through_walls`
  through the real step and face-set commands. A separate slice integral
  supplies the material volume, and the loaded planar area gives the
  expected force. This test is separate from the historical spline replay.

## Blind ends in the analysis copy

A closed cut ending behind the other tool can leave a backing prism
with two curved sides. Its single tensor map is a valid CAD closure.
When the ends of the chord or the two incident curves share a tangent,
the extrusion carries a line of zero Jacobian. The parent solver admits
isolated certified vertices only.

`NativeFeature::prepared_analysis_parents` reconstructs and compares the
original CAD body before preparing a wide analysis copy.
`Spatial::into_analysis_body` uses that same preparation for synchronized
tool histories. The original constructor and strict replay remain available.
The solver's Jacobian and constraint criteria are unchanged.

The optional replacement requires a single polynomial tensor span with
constant weights, two nonlinear section directions, a straight Cartesian
product in the last parameter, and a certified simple-edge classification.
Both end faces must be entirely exposed. Every lateral side must have one
complete incidence on the source side. The neighbor may cover it with a
proper subinterval of its own domain. Embedded edges are excluded.

Split the section across its parameter diagonal. Apply the existing
regular section fan to each side. Its three subcharts split the original
two edges and the diagonal at their clock midpoints. Twin half-chords
and spokes match inside the replacement. Restrict neighboring traces to
the appropriate half of the original interval, respecting swaps and
reversals. Prove each trace equality on the rational nets. Each extrusion
inherits the original exposed end identities. A matching outward boundary
and certified positive orientation on the planar subcharts give unit
coverage by the winding number of the original simple boundary. Check
the entire incidence and span certificates again on the resulting body.
An incompatible clock, storage overflow or incomplete proof refuses the
analysis copy. There is no geometric fitting tolerance for this change.

Run `cargo test --lib analysis_caps` for at least 50 admitted polynomial caps
with changes of scale, translation and axis order, plus non-product
refusals. Keep the elongated parabolas in the seed sequence as refusal
tests whenever their end speed ratio exceeds SECTION_SPEED_RATIO. Changing
their clocks on one side would invalidate the interface. The solver test verifies that the persistent CAD does not
change and that both end loads are selected by original lineage.
