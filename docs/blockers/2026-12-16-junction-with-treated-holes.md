# Three-edge joints after separate perimeter and hole treatments

The moving-section joint works on the untreated perforated extrusion.
On the plate used for the operation tree check, the first failure when
adding it later can occur in an earlier, independent cap operation.
The native source has a rounded exterior sketch corner, a through circle
and a through spline loop. The top has a tangent-chain fillet on the
outer arc and its two straight neighbours, a circular hole chamfer and
a spline hole fillet, each 0.5 mm.

Two checks on copies of the saved native definition isolate the issue.

1. Add a longitudinal round or bevel at a remaining straight corner.
   The section planner changes the support partition. Replaying all three
   earlier end treatments can exceed the common integer representation
   or return `native_cap_cell_inconclusive` before a new end pick.
2. Begin with the original perforated sketch, treat the longitudinal
   edge and both incident end rails, then restore the other cap
   treatments. The joint itself replays and exports. Exchanging the
   order of the hole operations does not reliably recover the whole
   history. Either hole can be the first failing operation.

This is a downstream partition and certification issue. The observations
do not prove a folded cell or insufficient physical clearance. Do not
silently omit the earlier operations, change their dimensions or accept
an unproved span. The next investigation is to isolate the hole and
perimeter support strips before combining their end maps, retaining
the untouched traces at partial interfaces. No owner decision is needed
to investigate that construction.
