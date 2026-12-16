# Selective native stock edges

Select straight design edges on one outer end contour or through-hole rim.
In SolidCraft leave “Traiter le contour entier” off. Repeated picks of
the same sketch entity select it once, including all fragments of that
edge produced by the volumetric partition. The option explicitly selects
the full perimeter. Successive SolidCraft picks resolve the original sketch
entities even after trimming. The active assignment of a picked entity
is replaced. Other assignments survive. Equivalent profiles are grouped
by exact size. The native definition stores the resulting groups, not a
chronological click log. Whole-contour edits supersede the entire set.

On a contiguous set of treatments on one cap, replay fillets first.
Equal-radius fillets share a miter. Two distinct radii use the common-depth construction below. Chamfers may differ in size.
For mixed profiles use the actual rational height on the fillet to
intersect the chamfer plane. Its axial extent must cover the fillet
radius. These guards apply across the cap, even for disjoint selections.
Refuse more than two radii, insufficient support, failed Jacobian checks,
partial edits after a full contour and interleaved groups. A refusal
preserves the prior definition and body. Run the same integration test
target with filter `successive_original_stock_edges` for 50 generated
cases with reversed pick order, serialization, replay and STEP export.

Only selected wall regions get treatment lineage. Off-contour supports
may change parameterization. The crossed-pocket path can isolate the same
peripheral band as for a whole contour. A successful edit does
not certify a mechanical space.

The optional sorted nonempty list `entities` on a native_feature_v1
cap_treatment stores sketch IDs, never STEP indices. Absent means the
original whole-contour operation. New readers accept legacy records,
old readers may reject the additional field. Reject unknown or missing
lineage, open or branching outlines, unsupported free ends and attempts
to rebuild this selection as a full section treatment. Persistence
checks the set of treated entities against the reconstructed boundary.

Run `cargo test --profile iter --test transverse_profile_cut selective_perimeters`
for 50 generated rotated, translated and scaled crossed stocks, including
the 14 proper nonempty subsets of four sides, replay and atomic refusal.
For a rectangle, the analytical removal equals selected length times
the integral of the offset minus one integral of its square per selected
corner shared by two selected edges. See the [crossing contract](rectangular-cut-crossing-circular-pocket.md).

## Partial rims with oblique ends

The original sketch entity can span several visible edges. The operator
reads all pieces at the chosen cap and matches their design lineage before
discarding any piece. At a node shared by two straight pieces take inward
material normals `n` and `m`, with arbitrary positive scaling. For a unit
profile offset the common endpoint displacement `D` solves

```text
n · D = selected(n) |n|
m · D = selected(m) |m|
```

The selection flag is zero or one. Both selected gives a miter. A free end
slides along the untouched side, since that side's normal component must
vanish. A reentrant corner and a hole use the same equations with the
material side read from the volume. At a split along a selected straight
line use just its normal displacement. Refuse a transition to a collinear
unselected entity, a missing or branching endpoint, or a curve incident
to an active endpoint. Every affected straight span must keep positive
projected length at maximum offset. Projected length varies affinely in
the offset. All previous local Jacobian and interface checks still apply.

Rational unit normals give exact motions after input quantization. An
unselected sloping side only contributes a homogeneous equation. Its
length never needs approximation. For a selected straight side with
irrational length, scale its normal by its largest absolute component.
Bound the length by a dyadic square-root enclosure, use its midpoint and
apply the absolute inverse of the two-row system to the interval radii.
The sum of the two component bounds controls Euclidean error. The split
case uses the normal projection instead. Use one precision for the entire
selection, so both endpoints and all fragments use identical distances.
Linear interpolation between the endpoint directions and multiplication
by an offset in `[0, width]` make the maximum endpoint error times width
a bound on the whole treatment surface. Require this to fit `APPROX`
and record `enclosed_line_normal` and the bound on affected regions.
Exhausted precision or coefficient capacity is a refusal. Mixed profiles
involving this approximation on the same cap remain unsupported.

The opening of a polygonal through cut is eligible when its wall has
native through-wall lineage. Blind-pocket floors, transverse openings,
the three-edge corner net and full-contour offsets retain their own
contracts. A selected group cannot fall back to a full contour.

### Reproduce the host sweep

Use a fresh persistent workspace, SolidCraft CLI 0.63, the WASM Rust target
and `wasm-tools`. The plugin build script replaces its staging and package
directories inside this workspace.

```sh
mkdir -p "$HOME/solidcraft-artifacts"
work=$(mktemp -d "$HOME/solidcraft-artifacts/individual-edges.XXXXXXXX")
scripts/headless_plugin/build.sh "$work"
python3 scripts/headless_plugin/empty_document.py "$work/empty.sc"
python3 scripts/headless_plugin/individual_edges.py "$work"
cargo test --profile iter --locked --offline --test section_patches oblique_cap -- --include-ignored
```

Each document starts with a fully fixed sketch. The host returns the
edge indices after extrusion. The sweep reopens the untreated part for
each independent selection and checks closure, measured volume, the
stored revision digest and the exact set of treated sketch IDs. It writes
one row per pick to `edge-picks.jsonl` and exits unsuccessfully on any
failure. Optional case names after the workspace restrict the sweep.
For a straight side of length L, intersect its parallel at distance d
with both adjacent lines. The change in length is linear in d, giving a
swept area of `L d + slope d²/2`. Integrating the two terms over the
meridian gives an independent volume check for a chamfer or a circular
round. The Rust suite also checks replay, map classification, transforms
and atomic refusals.


## Two round sizes

Replay the smaller radius r first. On the common strip, affine depth d
maps to H = d² / (r (1+(1-d/r)²)), the exact smaller circle height law.
For d between r and R use H=d. The larger round is a certified profile
fit, recorded on its treatment regions. A piecewise cubic Hermite
candidate x approximates sqrt(H(2R-H)). Check monotone Bernstein rows,
endpoint contacts and both signs of the cleared polynomial inequality
|x²-H(2R-H)| <= APPROX x. Since x is nonnegative, the offset error
at equal physical height is at most APPROX, including the shared zero.
This bounds the meridian, not arbitrary extrapolations of the joint.
Both wall patches use one corner trace. The join can have a crease.
Only straight stock selections with orthogonal transitions qualify.
Reject extra radii, incompatible gauges, insufficient depth, unresolved
bounds after six bisections, integer overflow and inconclusive Jacobians.
Contact rails follow the existing singular-set contract. Mechanical
admissibility is separate. Test `unequal_stock_rounds` exercises 50
seeded pairs with both pick orders, scales, translations and replay.

## Orthogonal exterior junction

On the isolated perimeter of a crossed stock, select the vertical edge
alone or together with both adjacent design edges on one end cap.
Leave whole-contour selection off. The plugin verifies the vertical pick
and matches the two wall identities against the cap selection.
The native stock_junction edit stores the sorted sketch entities, wall,
cap, scope and operation. Replay resolves the shared vertex again.

Require two straight, untrimmed bilinear perimeter bands, perpendicular
inward directions and positive clearance beyond the radius or equal
setback. Retain the cap construction's interior radial rows and the
opposite seam of each band. Two rational circular arcs meet on the
vertical round. Their radius follows the end meridian down to zero,
giving a spherical octant. Linear profiles give a planar bevel closure.
Exact on quantized inputs. Require certified span orientation allowing
the declared cap contact rail, exact interface agreement and shell
validation. Mechanical admissibility is separate. Refuse ambiguous,
incomplete mixed picks, incompatible bands or failed certificates.
The generated three_incident_stock_edges suite covers 50 crossed
histories including replay, split STEP and transactional refusals.
