# Global physical THB on materialized sweep atlases

Capability, experimental Python adapter. `atlas_thb.domain.Atlas(points,
rows, links)` takes an **already audited** connected cubic sweep complex
in its local material frame. Work on its actual homogeneous rational nets,
not on a history replay or a substitute domain. `read` accepts the existing
materialized extraction dump. Points are exact homogeneous mm coordinates;
rows are nonnegative rational partitions of unity. Full ordered trace rows
identify conforming contacts. Same-axis high to low interfaces only. Cubic
boxes and triangular terminal prisms with exposed triangular ends; a reversed
prism has its opposite side attached at local low sweep. Local parameters
run sweep, height and negative depth on forward boxes. Transverse refinement
needs an exposed concave bend on a lateral height face. Mark signed projected
curvature along both outer sweep rails of those faces with the existing
mixed graded policy. This is placement by sampled curvature, not a stress
estimator; it does not detect every sharp corner. No inherited grid or lift.

Inputs: mixed displacement job, full planar start clamp, uniform traction
on the complete exposed end flat, one isotropic material. Both flats must
attain the extrema of the homogeneous control hull in local height. The
optional proper orthogonal local-to-world `axes` and translation `origin`
place the entire model; load, returned displacements and stress are world
quantities. Coordinates and trajectory must resolve in double precision.
Use `solve` with grid count, depth 1–6, component budget and Gauss order
4–23. Existing support extension (0.001), lookup/leaf limits, GRID_MARGIN,
checking of equilibrium and budget apply. No new CAD tolerance. Refuse
missing or incompatible incidence, disconnected graphs, invalid rows,
weights, material, frame, extrema, no marks, exhausted budgets, nonpositive
sampled measure or solve failure. No implicit fallback. No host routing.

Geometry validity and declared boundary zeros are upstream prerequisites,
not inferred by the adapter. Map components are cubics in each variable
after the prism Duffy substitution (homogeneous degree three); sample at
four unisolvent nodes per direction for the shared numerical tensor rule.
The extra collapsed face has zero volume. Physical Q2 THB gradients do not
invert a singular chart; bounded gradients on a compact domain give finite
entries. Composite Gauss moments, support selection, conditioning and
pointwise stress still require problem-specific checks. One global space
can couple material through a void; no contact or separate-body model.

From the worktree root with `PYTHONPATH=scripts:scripts/experiments` and
single-threaded BLAS:

```
env -u SCT_THB_STENCIL SCT_MIXED_T3=1 python3 -m unittest discover -s tests -p test_atlas_thb.py
cargo build --release --locked --offline --example physical-grid-cells
B=target/release/examples/physical-grid-cells
export SCT_THB_STENCIL=rust
python3 -m atlas_thb.solve "$ATLAS" "$JOB" "$FRESH" --kernel "$B" --q 8
python3 tests/atlas_thb_covariance.py "$ATLAS" "$JOB" "$FRESH" "$B"
```

T3: 50 seeded braced sweeps with varying topology, dimensions, tractions,
random labels and transformed copies. Check independent integrated polynomial
volume, load, reaction and covariance of displacement, stress and energy.
Use projective depth maps with nonuniform positive weights on three
other generated domains. Replay any default-grid atlas solution after a
scale, rotation and translation, testing an interior point of every chart.
Also check the prism collapse against a closed form, invalid inputs and
rejection without mutation. The reference fan is an integration exercise,
not a substitute for generated coverage or an accuracy claim.
