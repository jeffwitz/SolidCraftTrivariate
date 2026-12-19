# Boundary-conforming planar morph guides and topology gates

Kind: Capability. Isolated numerical experiment in
`scripts/experiments/boundary_morph`, not a kernel, printer, CAD or solve
operation. No protocol for a scientific comparison. Intermediate curves
are disposable construction guides, **not** offsets to be manufactured.
The [metric front](concentric-fronts.md) remains a separate operator.

## Inputs, checks and refusals

One simple planar exterior and at least one disjoint, unnested hole as
cyclic polylines without repeated ends. Positive collar depth and target
mesh pitch in the same units. Reverse orientation as needed so material is
on the left. Intersect displaced edge lines to seed a mitered collar on
**each** wall. Refuse invalid loops, inverted strip corners, touching or
misplaced anchors, missing triangulation chords, incomplete area, nonpositive
triangles, unsolved potential, ambiguous changes or unsupported mappings.
The input is copied. A narrow ligament can require a smaller depth or its
own transition. Never shrink a process requirement silently.

Only the pilot polylines are meshed. A filtered Delaunay triangulation
must preserve all chords and material area. Collinear subdivisions are
recognized by original edge provenance, not a short-edge filter. Free
midpoints break interior rim-to-rim chords of identical prescribed value.
Positive mean-value weights reproduce affine functions on interior stars.
Solve a discrete Laplace problem with hole anchors at 0 and exterior anchor
at 1. This is a relative progress coordinate, **not distance or time**.
Require interior values strictly in (0,1), normalized residual below 1e-10,
relative area consistency 1e-10. No new kernel tolerance. Floating point
checks are diagnostics, not continuous-domain or exact certificates.

## Topology before morphing

1. On the pilot mesh, compute point-to-segment distances to each complete
   anchor loop at vertices. In each triangle intersect the linear fields
   `di=dj` and clip against all `di<=dk`. These are **inter-component**
   medial guides, not the complete medial axis: there is no within-wall
   self-contact detection or 3D medial surface. The exterior field clips
   contacts too. Sort first contacts between holes and union component
   labels, grouping equal values. This is a candidate ancestry tree, not a
   time-resolved simulation of erosion or a bead clearance certificate.
2. Independently sweep the potential sublevels. A triangle edge enters at
   the larger endpoint value. A union of two hole groups records a fusion.
   Simultaneous events coalesce. Reserve an interval on both sides of each
   fusion (default 1/5 of the smaller adjacent level gap, a guide setting,
   not a physical tolerance). Stop only affected branches. A third, unrelated
   component need not stop. Refuse exactly sampled mesh vertex levels rather
   than break a tie by perturbing geometry.
3. Admit a regular band only if **the same set of hole identities** occurs
   in both trees. Never compare the numerical heights of the two trees.
   `Branches.connect` rejects different ancestry, missing common branches,
   or stations crossing a transition limit. A mismatch reserves the
   intermediate band too. This is a necessary compatibility screen, not
   sufficient for a high-quality bijective spline map.
4. Label each regular polygonal level via its crossed mesh edges on strictly
   increasing paths from each opening to the exterior. No centroid matching.
   Reuse one path per branch as a moving seam and normalized arclength around
   each level. The returned samples guide a mapping; straight interpolation
   between samples is **not** certified fold-free. No chart is built across
   a merge. The remaining multiway cavities need dedicated transitions.

On the concave three-hole fixture, the two pilot pitches give inter-hole
contact 2+3 first but harmonic union 1+2 first. Four branches survive, the
intermediate one is withheld. The second fixture with agreeing 1+2 retains
the fifth branch. These are engineering regression cases, not a universal
prediction about the locations or ordering of medial events.

## Single annulus with native rims

The example section Y = −20 mm uses the [same 72 cubics](../../tests/references/concentric_section.txt)
and the exterior lines and two rational R2 corners of that straight entry.
It is not the intersection region. The sampled pilot rims are not reused as
physical edges. When all guides and both oriented rational rims see a
common polar origin, invert the original angular maps by bisection. Use
these two radius functions as the clamped end rows of a cubic radial spline.
Periodic cubic angular averaging of ordered guide radii supplies **free**
interior rows. Only the end basis functions carry the physical corners,
with support limited to the first and last radial knot intervals. This
avoids extruding an exterior corner through the whole chart. Rays need not
be orthogonal to the walls.

For fixed angle, positive successive radius differences give positive
radial derivative by the B-spline derivative formula. Interior rows use
common nonnegative angular weights. End-row bracketing is checked on the
requested rays only, not for all angles. The analytic map has Jacobian
`rho * d_r rho` in radial/angular order where differentiable. The physical
boundary curves are evaluated directly, not refitted; numerical inversion
is checked to 1e-11 relative to the evaluated radius scale. **Not** an
exact rational tensor volume, a closed-span Jacobian proof or a C1
mechanical space. No certification of intermediate offsets, no existing
CAD or mechanical qualification altered.

## Reproduction

Use Python 3.12 with NumPy, SciPy and Matplotlib (same environment as the
[periodic turn experiment](../../scripts/experiments/periodic_turn/README.md)).
No external CAD file is required. From the repository root:

```bash
M=$PWD/scripts/experiments/boundary_morph
python3 -m unittest discover -s "$M" -p 'test_*.py' -v
ruff check "$M"
cd "$(mktemp -d)"
MPLBACKEND=Agg python3 "$M/draw.py"
```

Tests include seeded families of 50 one-to-four-hole inputs per suite,
rotated, translated and scaled copies, analytic logarithmic annulus,
independent boundary readback, hole containment at regular stations,
simultaneous events, ancestral conflict, continued unrelated branch and
refusals without source edits. `map.npz` is sampled visualization data,
not a job format. `morphing.pdf` has the native section, multi-hole event
sequence and compatibility screen. Exports are illustrative, not G-code.
