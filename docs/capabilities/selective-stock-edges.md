# Selective native stock edges

Select one or more straight design edges on one outer end contour.
In SolidCraft leave “Traiter le contour entier” off. Repeated picks of
the same sketch entity select it once, including all fragments of that
edge produced by the volumetric partition. The option explicitly selects
the full perimeter. A subsequent command on the same perimeter and cap
replaces that treatment's selection and size. Select the desired edges
together. Independent radii on the same cap are outside this contract.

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
