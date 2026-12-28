# Claim · shared interior motion on the conforming grid

The [protocol](motion-protocol.md) was frozen in `c82319e7e`. Transfer
code was locked at `bc1d53b7e` before the 16 reserved transfers. The
reviewer's notebook already knew all 19 synthetic vertical histories.
This is a replay and a separate test of one transfer to Hex20. No generic
acceptance, native CAD change, shipped optimizer or new mechanical solver.

## What moves

Let X = P/W be an oriented parent restriction. Use X' = X + d, with the
same polynomial correction d on both sides of a common face in matched
coordinates. The prior [Cartesian identity check](spline.md) supplies
equal X across those faces. No proportionality of W is needed to move the
common geometry this way. In homogeneous form X' = (P + W d)/W. The
product can increase the required degree. For a physical affine
displacement a + B X', the old space must now also represent B d.
An old affine test therefore cannot qualify a moved analysis space.

The notebook identifies samples by proximity, freezes all lateral walls,
and moves points in the plane independently of height. Horizontal face
interiors can move within their plane. No guarantee for embedded regions,
material interfaces, cracks, independent contacts or general curved caps.
Use declared incidence and protected design regions in any implementation.

## What survived the transfer

Use the original 6 mm parametric grid and original node numbering. Apply
the selected displacement by evaluating its tensor interpolation on that
grid. Keep all element counts and side incidence fixed. This is one
transfer rule, without sizing again on the moved geometry.

| Check | Original | Moved |
|---|---:|---:|
| Planar cells below 0.2 on sampled closure | 32 | 2 |
| Hex20 elements marked by FieldCraft | 352 | 28 |
| Hex20 invalid across 20,895 elements | 0 | 16 |
| Hex20 undetermined | 0 | 0 |
| Decks with no invalid or undetermined element | 19 | 18 |

The linear and quadratic candidates leave 14 and 4 planar cells under
the threshold respectively. The archive reports 14 and 2, then zero
after selection. Here the quadratic candidate also folds on
`rounded_pocket_blind_r2` (minimum −0.349 against +0.268 in the notebook).
A separate call to the original jac method reproduced the local failure.
The cause of the difference is unknown. The linear candidate leaves two
planar cells below 0.2 there, corresponding to 12 marked sized elements.
The other 16 marks belong to the invalid flange elements.

The largest relative node motion discrepancy is below 3.52e-17 and
sampled lateral node drift is zero. A separate connectivity readback
with independent.rs found the original free face counts and no open
edges, coincident nodes or mismatched midsides on all 19 meshes.
The largest edge ratio reaches 960.6 on the blind slot. The maximum
ratio per model increased by more than 0.001% on 15 of 19 models.
Treat angle, anisotropy, metric size, grading and validity separately.

On the plate the worst edge length ratio rises from 13.67 to 276.64.
Measurement of the corner chords of element 111 gives 0.01807 mm and
5 mm. An angle objective allows extremely thin cells. On the flange
FieldCraft's minimum reported scaled Jacobian exceeds 0.50 while its
full polynomial determinant check rejects 16 elements.

The following additional diagnostic isolates the failure. On flange
element 1477, at local (0,11/20,0) on the unit cube, interpolation of
the **serialized decimal coordinates** in the 20-dimensional serendipity
polynomial space gives det J = −0.00462428730571. This sign is exact.
It also implies a negative neighbourhood inside by continuity. Run

```sh
python3 -B motion_witness.py folded-element.txt
```

The original motion evaluated at the corresponding one-sided point
on column0/patch12_layer0 (closure cell 228, zero based, planar local
coordinates 0 and 0.275) gives approximately +0.25474 after restriction
to the sized cell, including the 2 mm axial scale. This local comparison
does not certify that map everywhere. Recheck the continuous analysis
map and each exported element independently.

## Energy replay

| C0 cubic without field weights | Free DOFs | Before (N mm) | After (N mm) | Relative errors |
|---|---:|---:|---:|---:|
| Flange | 59,616 | 0.0409496646 | 0.0409995181 | −0.71% to −0.59% |
| Counterbored plate | 18,090 | 0.000341300138 | 0.000342434824 | −4.12% to −3.80% |

These use the notebook's reference values and its own C0 solve on the
closure grid. Neither the Hex20 export nor the smooth shared-trace Rust
solver was used for these energies. No local stress conclusion.

## Replay dependencies

Rebuild the pinned bodies and FieldCraft CLI as in [the FE study](README.md).
The supplied external notebook is not redistributed. To recreate the
review module from the archive pinned in the protocol, use the definitions
in code cell indices 4 and 6 of points_interieurs.ipynb through sine and
improve respectively. Omit the notebook loops and exploratory optimizer.
Save as ext_motion.py on PYTHONPATH. Set W to a directory with the pinned
bodies in rebuilt/, change the loader from bodies/ to rebuilt/ and point
the study path at this directory. For the energy replay use the functions
and cases from cell 8 with the quadratic move and degree three only.
Use a single BLAS thread for motion and two for the energy solves.

```sh
mkdir -p "$work/moved"
export OPENBLAS_NUM_THREADS=1
python3 -B motion.py development "$work/moved" "$cli" > "$work/dev-move.csv"
python3 -B motion.py reserved "$work/moved" "$cli" > "$work/res-move.csv"
```

Review failure columns and all rejected candidates. In [motion.csv](motion.csv)
positive1 and positive2 are sampled flags only. Compare exported elements
against the 6 mm rows of order 20 in [results.csv](results.csv).
