# Selective native stock edges

Select one or more straight design edges on one outer end contour.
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

The native cap operator classifies the complete contour before filtering
by wall lineage. Each vertex needs two incident straight pieces. At a
transition to an untouched edge the two inward normals must be orthogonal
so that the endpoint displacement is tangent to the untreated wall.
Consecutive treated edges use the existing miter. Off-contour supports
may change parameterization but only selected wall regions get treatment
lineage. The crossed-pocket path can isolate the same peripheral band as
for a whole contour. Exact input after host quantization, no new tolerance.
Keep existing Jacobian and contact-rail checks. A successful edit does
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
