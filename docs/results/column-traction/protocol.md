# Claim · Traction jumps on the counterbored plate

Freeze before computing traction. The prior 4 mm inspection compared
tensor components and displacement at 6072 pairs. It was not a traction
test. Single diagnostic on the installed public counterbored_plate body
SHA256 786f347b8a2cc4b749187c4e0db141698048be716ccf5b3955998c413a53d5d6
using 195b1ad0d, --faces feature-1 feature-3 1, same material and
restraints, nominal spacings 4, 3 and 2 mm. No adaptation, tuning,
stress accuracy threshold or population claim. No unseen model.
Use the normal of the native wall, never a tessellation normal.

Report 100 times the Euclidean norm of (stress A minus stress B)
times the same unit normal divided by nominal seat pressure
(force over loaded area, 1 MPa). For each pairing use the orientation
and both subdomains. Check geometry independently by rational B-spline
evaluation and analytic tangents on both sides. Check normals up to sign,
positions, displacement and tensor symmetry. Check the projection against
an independent traction calculation using outward normals and against
synthetic continuous and discontinuous fields.

Keep all 92 pairings, distinguish full from partial. Main statistic is
the sampled maximum, also report area-weighted RMS by 6x6 Gauss sampling
on each of four equal parameter subrectangles per interface. Keep the
original 11x6 endpoint-inclusive grid as extra witnesses for maxima.
Use exactly the same probes for all spacings. The Euclidean distance
to the nearest of four circles (radius 5, z=5 mm) defines the groups:
above 1 mm, above zero through 1 mm, and on the edge (1e-9 mm numerical
recognition). Also report the range through 0.1 mm, full/partial splits,
the original grid independently and the overall maximum. No deletion
of outliers. Exact edge probes have zero area, give discrete incident
values and the solver's knot-side convention, not a physical limit.
No continuum supremum, proof of convergence or local stress qualification.
Keep failures and missing probes visible.
