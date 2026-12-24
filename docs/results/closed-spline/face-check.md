# Follow-up before the last FEM solve

The frozen selector at e7e88db79 refused rim-concave-inside before
assembling the first FEM load. Netgen reported zero end faces.
The sole upper horizontal face has the expected area to 6e-14 mm²,
but the reported centroid differs by (+9.60201e-7, +1.45470e-7) mm.
The original face check remains failed. The crossing repeat completed
without this change.

Independently recompute the top area and both first moments by adaptive
integration of the oriented STEP edge coordinates and derivatives, on
all eight bodies. Preserve the 1e-7 limits on area and centroid distance.
Also require the original face area and elevation checks, one top,
one clamp and unchanged selection on all previous successes. No fit
to a target centroid. If this succeeds run the previously blocked case
with the same meshes, probes, loads and gates, labelled as a follow-up.
No change to the native geometry, traces or IGA results.
