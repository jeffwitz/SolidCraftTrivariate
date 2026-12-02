# Embedded-edge terminations: design gate before L6

Kind: Capability design note; no termination operator is qualified here.
Authority: the owner-approved embedded-edge specification, L6 and Q12.

## The interface obligation

For a complete extrusion edge, the two transverse caps of its folded parent
are exterior faces. Replacing the outer row changes the cap outlines, as the
desired material edit requires, without changing another parent.

A blind-pocket edge has a different endpoint: its lower cap shares material
with the layer below the pocket floor. Coordinated preparation can give both
layers identical original cap maps. This fixes preparation without solving
the later termination. A constant fillet in the upper folded parent changes
its cap map. The original lower support then fails the exact interface
identity. A positive Jacobian in each edited upper span cannot repair that
missing connection.

Let F+ and F- be the maps on the two sides of the floor interface, with the
stored N2 correspondence rho. After treatment the necessary condition is

    F+_new(s,t) = F-_new(rho(s,t))

on every common interface region. Keeping F-_new = F-_old generally violates
this condition. Extending the same fillet through the lower layer is also
wrong: it changes material below the real design edge. The current public
path must refuse this interaction atomically, retaining both the actual
selection endpoint and the unchanged lower material.

## Preparation that is allowed before this gate

Copy the same exact section template through compatible source columns, keep
the original axial intervals, and distinguish geometric support pairs from
real design-edge pairs. A support copy below the floor has no invented design
edge. Its cells may remain separate native parents. Floor cells remain
unchanged. This is a material-preserving preparation with an explicit reason
for its local topology change, not a way of declaring the termination solved.

## Two implementation directions to compare

### A. A prepared regular three-dimensional corner neighborhood

Prepare corner parents that own the edge endpoint and its incident design
faces before any edge operation. A later edit may change their interior
controls along with the edge parent, while preserving all interfaces on the
outside of that prepared neighborhood. No persistent parent is created by
the edit.

The proposed two crossing knot lines on one boundary face are a possible
layout, not a proved volume construction. Before implementation, a complete
control-net witness must establish all of the following:

- the three physical design edges and the extra parameter half-line have
  explicit semantic assignments;
- the source neighborhood is a one-to-one material partition;
- the target fillet/chamfer surfaces and their endpoint contacts are the
  requested physical geometry, rather than a convenient interpolation;
- all outer interface maps remain exactly identical;
- the new parent maps have the claimed regularity and no interior fold;
- two edge treatments and their replacement share the same parent identities;
- the corner/edge size domain is defined geometrically, with typed refusals.

The 2D winding argument for a planar collar is not a proof of these 3D
conditions. Nor does an exact circular edge profile determine a unique
three-edge vertex blend.

### B. A prepared neighborhood with an explicitly declared singular boundary

D4 permits a collapsed parameter face, edge or point if physical validity is
proved. Existing singular-map and quotient-certificate utilities can be
reused. The new operator must still preserve persistent parent identities,
provide exact traces and prove the physical material partition. A zero
Jacobian alone does not establish either validity or invalidity.

This option must not silently restore the old strategy of allocating polar
Bezier children during every edit. Its singular set belongs to an explicitly
prepared native-parent layout, and analysis admissibility remains deferred.

## Recommendation and required owner decision

Keep the regular full-extrusion capability and its empty singular set as the
qualified first path. For L6, first construct a small complete 3D witness of
option A with one endpoint on an interior material face and with three edges
meeting at a vertex. Compare its actual parent count, exact target geometry
and certificates with option B before choosing the production corner layout.

The owner decision requested by Q12 is the acceptable corner/termination
construction and its permitted singularity policy, not permission to weaken
interface checks. Until that layout is approved and certified, the kernel
reports the changed internal interface as an unresolved coupled termination.
This document does not approve an unverified regular vertex template by
analogy with the successful planar construction.

## Rejection witnesses for the eventual operator

Use the prepared blind-pocket source as the first endpoint test. Its lower
material must remain identical as a physical set, and no selected edge may
continue below the recorded pocket floor. Include an oversized request,
interaction with a nearby bore, incompatible endpoint sizes and two
successive edits. Preserve every failed witness. The T3 qualification adds at
least 50 generated admitted configurations and their rigid/scaling transforms
before declaring the capability qualified. T0–T2 use up to five
mathematically diverse cases and do not claim qualification.
