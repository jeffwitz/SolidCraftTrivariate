# Paired weight and loading control

Freeze before measurement. Retain the exact 15-parent shaft, physical
parameters, solver, order 8 integration, section grid, six Rust
discretizations and six matched FEM references in shaft-protocol and
shaft-matched-protocol. Compare each polynomial space V to V/W with
the same active coefficients, where W is the unscaled homogeneous
denominator of the original chart. Require equal trace denominators,
matching W derivatives on promoted faces and unchanged free counts.
Use the retained polynomial combined solutions. Recompute weighted
combined fields and both variants with the Bessel term removed.
Run the lower budgets first, holding back the higher levels. Retain
failures. Check reduced residual below 1e-8, full coverage, unchanged
geometry and classical analytical reproduction for rational fields
(relative displacement and full tensor on the section below 1e-7,
relative energy error below 1e-7). No required improvement on the
combined load. Compare signed energy bias, displacement, tensor,
end tensor and von Mises against the same analytical field. Use
linearity to separate the added mode by subtraction. Report the cross
term rather than adding error norms. No general efficiency claim.
