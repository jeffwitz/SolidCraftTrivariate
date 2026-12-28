# Additional reference sensitivity check

After the nested runs, before a third FEM. The chord case has a 3.562%
crossing tensor variation between the STEP FEM meshes, larger than the
2.162% gap from nested IGA to the finer mesh. This warrants an additional
diagnostic on that case only. The diameter check has no such inversion.

Keep every original result and criterion. Remesh the unchanged chord STEP
with cubic FEM, bulk 3.5 mm, probes 0.60 mm, rims 0.85 mm. Compare
the original fine FEM, final nested and aligned calculations to this
third mesh using the same sites and group metrics. Report the evidence
even if sensitivity increases. No change of reference for the primary
outcome and no claim of asymptotic convergence.
