# Additional paired FEM solves

Requested after the fixed size FEM runs and some IGA measurements.
Keep the [original protocol](shaft-protocol.md). For each measured Rust
free vector dimension, search uniform Gmsh size targets by dimension
alone. Take the first complete mesh within 1% relative to the Rust
dimension, without looking at stresses, energy or any solution during
selection. Keep size and count logs. Do not average or extrapolate.
Report the same section metrics, residual, torque and energy, retaining
all original runs. Compare displacement, tensor, von Mises and the end
region separately. Show signed von Mises maps for each upper pair.
For diagnosis also separate the in-plane and axial shear contributions
to squared tensor error. No generic superiority claim.
