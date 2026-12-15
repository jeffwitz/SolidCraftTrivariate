# Claim protocol · where is the stress concentration?

Freeze before FEM stresses or curvature measurements. One fixed engineering
case, no transfer claim. Starting revision ef57b5e3. The known display and
the previous order-12 results motivate the question.

* Native feature SHA256 64a38bb01fa67c2da6517b81360361959d0a5316b2637506dc2607e2a2af6e81
* Job e9de39e88acfbf60987008463b3a9d47f82814e4629ec7d3d9c24bf985954f3f
* Order-12 coefficients 81e5bd8ab1cf16bbd779bc9ba254ab9bb28de9eefa65117703876e6283ad3577
* Point VTU aaa9095f4b5b676facefc5a074ea8b5e73e161460bbb801e279ef1767789587d

Replay the unchanged history. Use the resulting native boundary only as
mesher input. No external solid operations. Earlier mesher feasibility
probes saw inverted curved elements and a discrepant default surface-kernel
mass. Verify integrated FEM volume against 166928.99022 mm³ and area
against 3066.94784 mm² to 0.1% each. Check the applied resultant and
reaction within 1e-6 relative to integrated force, free residual below
1e-8. Use full-domain isotropic displacement FEM independent of the IGA
coefficients. Use quadratic or higher tetrahedra with boundary curvature
where admissible. Audit element orientation. Preserve unsuccessful trials.
Clamp z=0. Apply minus one MPa in Z on the flat z=50 end. No lateral
constraint or traction. E=70000 MPa and Poisson ratio 0.33.

Compare physical von Mises directly from the stress tensors. Evaluate
the lateral profile curvature from the native wall, including one-sided
limits at joins. Curvature refers to that planar section, not all edges
of the part. Use the section through the known IGA display maximum
(y=-19.4705 mm) and hold out y=-14 mm. Sample along the entire profile
at 0.5 and 1 mm normal distance into material on a common arc grid at
most 0.1 mm apart. Primary observable is the 0.5 mm trace. No nodal
stress recovery. Also track the raw whole-volume peak of interior FEM
samples and its position, especially near the blind end. Identify the
sampling convention. Do not equate an offset peak and a boundary maximum.

Refine around both lateral tips and the back of the cut. Use at least
three successful meshes, up to six levels or workstation memory limits.
Keep the geometry and sampling fixed. Require two successive changes
below 0.5% in energy. Per trace require two successive relative L2
changes below 3%, relative peak changes below 5% and movement of the
largest sample below 0.75 mm. Use the finer value as denominator. Apply
the peak criteria separately to the raw volume search. Report failures
individually. No assertion of a finite limiting maximum at a sharp edge,
nor of a known exact continuum error.
