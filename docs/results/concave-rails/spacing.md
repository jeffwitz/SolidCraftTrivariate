# Claim · Spacing near a smooth concave contact

The [primary protocol](spacing-protocol.md) at bf827314e passes its
sampled thresholds on four loads. The [supplement](spacing-diagnostic.md)
at 93192d2f4 reproduces the review. These are finite Python comparisons.
Keep the [original results](README.md), including the failed levels.

## What changes

For distance t=i/m from contact use (t+19t^4)/20 in place of (t+4t²)/5.
The primary run changes all four graded lists. The supplement changes
the two strip lists only. The neighbours still have quadratic grading.
Both keep both contact equations, 8 background divisions, two cells per
longitudinal span, the original parent maps and the same reference fields.
The saved controls used 36 local divisions and a different background
(10, or 6 for the quarter boss). The cost ratios compare whole recipes.
Only the two new 20-division runs isolate where the grading changes.

The first three loads are replications with known answers. The annular
boss with axial pressure was held out for this spacing comparison only.
The FEM data are reused from the prior independent section, Fourier and
axisymmetric computations. They are not new independent 3D meshes.

## Paired results

All local values are percentages of the largest absolute reference tensor
component over the common probes. We compare raw components on each side.
The 20-column is the frozen primary verdict. The last three columns use
the supplementary strip recipe. See [all rows](spacing.csv) for peak,
tangential, von Mises, individual wall, quadrature and condition data.

| Load | Free unknowns, old → new | Old local | 16 local | 20 local | Strip local | Strip energy | Strip displacement |
|---|---:|---:|---:|---:|---:|---:|---:|
| Oblique step | 270350 → 108950 | 4.658 | 4.634 | 3.144 | 3.143 | 0.028 | 0.108 |
| Varying pressure | 270350 → 108950 | 4.639 | 4.466 | 3.056 | 2.963 | 0.028 | 0.110 |
| Pocket | 274030 → 111190 | 4.488 | 4.760 | 2.997 | 2.974 | 0.031 | 0.083 |
| Axial boss | 199248 → 104592 | 3.035 | 4.482 | 2.805 | 2.669 | 0.006 | 0.032 |

The review's three counts agree. Its scan script replaces all grading
but the archive lacks a driver for the final three two-span solutions.
The primary displacement errors are 0.240%, 0.240%, 0.190% and 0.072%,
all higher than the controls (0.080%, 0.083%, 0.062%, 0.045%). The
supplement matches the three review maxima, energies and displacements
within 0.0000013 percentage point. It also improves displacement over
the primary in every case. The largest neighbour errors increase to
1.45–1.53% in the supplement. In the first three runs the worst strip
point now lies 0.8083 mm below contact. Retain the full wall scan.

The FEM 0.025 to 0.0125 checks passed. For the primary step, increasing
quadrature from 6 to 9 changed the local maximum by less than 1e-7
percentage point. The scaled condition estimate rises from 0.34 to
1.01 million on the step and 0.37 to 1.46 million on the pocket with
strip grading. The archived boss has no comparable estimate. Fewer
unknowns alone establish neither faster solves nor an advantage over FEM.

An extra diagnostic evaluates the two limiting directions from strip
derivatives at 52 stations per load including repeated span endpoints.
On strip runs the two estimates differ by less than 9e-8% of the tensor
peak. Across incident volumes jumps reach 1.313%, and comparison with
the one-sided FEM contact value reaches 1.582%. This diagnostic does
not certify a continuous stress field across volumes.

## Replay

In a disposable copy with the original Python dependencies, use one BLAS
thread. With the two source ZIPs named in spacing.py run the first command.
Skip it with the self-contained review bundle. The bundle also supports
running just the audit on stored outputs.

```sh
python3 spacing.py prepare /path/to/archives
python3 spacing.py solve
python3 spacing.py probe
python3 spacing.py audit
python3 limits.py step-20-6-strip vary-20-6-strip pocket-20-6-strip boss-20-6-strip
```

Carry the strip variant as a Rust regression candidate alongside the
primary and saved controls. First reproduce the full 3D map, trace and
two contact equations, then compare the same raw fields and balances.
Automatic grading, lateral boss loading and a terminating fillet remain
open. No meshing choice changes the design or product defaults.
