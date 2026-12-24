# Additional equal-size diagnostic on B2

After the first two B2 sizes, while B is running, both routes miss
the budget change limit with both directions graded. The first pair
also has different axial resolution. Keep all original results and
gates. Add a single separate diagnostic for the target B2 only. Geometry
counts give 141744 and 141750 free DOFs with the following choices
(in-plane, base axial, boss axial).

- Direct (6,4,4). Keep the 62k axial grid to isolate in-plane resolution.
- Matched (4,4,5). Compare at equivalent size.

Use the same double grading, 8-point planar quadrature, comparator, probes,
criteria and scripts. Compute each change relative to the new value.
This is a sensitivity test. No new held-out result or revised pass status.
