# Angular sweep of a planar section

The native ring planner must certify a single straight prismatic section
with positive weights, no axial layer interfaces and no embedded creases.
The radial control hull must stay on one side of the axis. It can meet
the axis along whole edges under the solid-core conditions below.
Crossings and isolated contacts are refused. The axis is parallel to X
or Y in the XY plane. Its offset is the other coordinate in mm. The
section initially moves toward positive Z. Angles are whole degrees from
1 through 360. Inputs follow the existing sketch quantization contract.

Every planar parent gets one angular span per quadrant plus a final
partial quadrant if needed. For half-angle tangent t, the homogeneous
angular controls are (1,0,1), (1,t,1), (1−t²,2t,1+t²). With span parameter
u the angle increases by 2 atan(tu). The volume determinant is the
original oriented section determinant times the absolute radius times
2t/(1+t²u²). Thus the sweep adds no interior zeros or folds. Nonzero
radius and disjoint angular interiors preserve coverage. The full turn
identifies the final and initial traces, with no external caps. The
section's exact interface maps and source identities carry through each
sector. Structural coverage, trace equality and orientation are checked.
Mechanical qualification remains open.

## Solid core

A straight section edge can coincide with the axis. Its exposed ends
must continue radially. Parents touching the axis must be trilinear
with constant weight. The planner moves their axial controls out to
half the smallest positive control radius and checks the resulting
spans again. This shortens radial ends while preserving the external
profile away from the core. The removed strip is filled exactly.

Each axial interval and angular sector receives a disk sector extended
along the axis. Its square boundary maps to two radii and two halves
of the sleeve arc. The arc halves share exact partial interfaces with
the sleeve. Positive planar orientation in the interior and a simple
sector boundary give coverage without overlap. The two arc halves
meet tangentially at one corner, producing a boundary rail after
extrusion. The axis itself is a regular corner of each sector. No
collapsed face or artificial bore is introduced. The former axial
edge disappears from the full-turn exterior.

The solid suite adds 52 generated placements, an axial shoulder,
and host volume checks on a shaft and a body with an internal void.

Quarter turns are exact. Otherwise the circular locus remains exact and
the endpoint is bounded. Machin bounds for pi and alternating Taylor
bounds for sine and cosine enclose the requested half-angle tangent.
Choose a simple rational in the admissible interval. The angular speed
with respect to that tangent is at most two, so twice the largest control
radius times the parameter error bounds the deviation for the entire
last sector under the same rational angular parametrization. The bound
must be within APPROX. Failure of the bound, storage overflow or an
invalid partition refuses construction.

The plugin uses the finished XY sketch and its curve IDs. Its new solid
stores a native body snapshot in the STEP presentation, without a new
history format. It is not linked to future sketch edits. Other operations
requiring a native feature history are unavailable for this snapshot.

Run `cargo test --locked --test revolution` for 52 generated rotations,
translations, reflections and scales, an L-section with complete and
partial sweeps, replay of the native body, STEP export and refusals.
The plugin test `revolve_sketch_snapshot` checks the sketch bridge,
embedded body and rejection of altered STEP data.

## Closed cavities in a full turn

A section hole becomes an enclosed void at 360 degrees. For connected
material with several sewn shells, the split-edge exporter selects the
outer shell using a vertex strictly beyond all other positive-weight
control hulls in one signed coordinate. A cavity cannot supply such a
vertex. Without a separating witness the exporter refuses. Disconnected
material retains the prior component policy. STEP represents the connected
case as one solid with oriented inner shells. The host regression uses a
20 by 10 mm rectangle with a concentric 4 by 4 mm opening and a 20 mm
centroid radius. The volume equals 184 times 20 times the angle in radians.

## Saved document replay

For a standalone snapshot, the host auditor selects `export-host-step`
on the embedded `native_nurbs_body_v1`. The CLI reads the native parents
and emits the same split-edge presentation as the plugin. Every final
body must have one unsuppressed source import, a complete timeline and
identical STEP DATA on replay. The same check applies to placed sections.
Unknown or malformed controls and altered presentation data cannot pass by
using the visible boundary alone. This is a persistence check. Geometric
error bounds, regularity and simulation eligibility remain separate.

The two 52-case sweeps in `tests/revolution.rs` check replay for translated
axes, orientation changes, rescaling, solid cores and bores. Zero-weight
controls must fail before publication.
