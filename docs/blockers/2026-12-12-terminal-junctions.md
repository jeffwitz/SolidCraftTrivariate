# Constant-size edge junctions

Owner direction: remove the original apex. The experimental termination
uses a planar cap parallel to the base at first contact. On each regular
pyramid face the two rails have equal length. At axial fraction f from
the apex, the sum of perpendicular distances to the rails is f times
the altitude from a base vertex to the opposite rail. Take the largest
contact fraction around the fan. For half interior dihedral angle a the
contact width is R cot(a) for a round and the setback for a chamfer.
This rule is for regular pyramids only. It also clips untreated faces.
It avoids tapering and leaves a sharp junction with the terminal plane.

Run with a FreeCAD-enabled Python interpreter:

    python3 scripts/experiments/terminal_junctions.py ~/solidcraft-artifacts/voie-C/apex

An unbounded sweep through the original apex failed the strict volume
decrease check on cut seven of eight equal rounds in OCCT. Using the
terminal plane first passed the eight fan cases and two additional box
corner controls passed with unequal rounds. The script checks volume
decrease, a single valid solid, STEP round trip, cylinder count and radii,
tip separation and terminal height. These are B-rep controls only.
The box controls intersect circular cuts with a crease, not a G1 blend.

The native extrusion operator assumes a straight axial column with a
noncollapsed end section. A faceted apex has neither parallel incident
rails nor a noncollapsed end. For perpendicular unequal rounds at depth
h from the cap, the two offsets are R - sqrt(h(2R-h)) with different R.
Using the same normalized circular profile gives different heights at
the shared seam. A shared linear height with those offsets is not a
rational polynomial profile. Relaxing the radius guard would be unsafe.
Next: build a common bounded seam with compatible restrictions on both
parents and certify the terminal patch separately. Do not feed OCCT
output back as native parents. No change to native admission in this probe.
