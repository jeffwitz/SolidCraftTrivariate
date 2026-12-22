# Capability: local exact interface validation

For one call to `NurbsBody::validate_structure`, validate parents and reject
duplicate identities as before. Associate each unique immutable borrow with
one lazy Bézier extraction. Only parents involved in a join need extraction;
all their joins can reuse it, including a self seam. No persistent IDs as
cache keys across calls, source mutation, thread-global data, serialized
cache or solver change. Peak retained cells are bounded by the sum of the
participating parent extractions rather than two extractions at a time.

Use the existing normalized common knot grid and budget. A piece contributes
the product of two index ranges: first grid point at or above its lower
bound through the last grid point at or below its upper bound. These are
**whole** cells, including partial parent faces. Detect duplicate and absent
assignments. Only identical domain and degree skip restriction/elevation;
identical positive homogeneous nets imply equality, otherwise retain full
rational polynomial comparison. Same orientations, reported cell counts,
refusals and exactness on quantized inputs. No approximation, validity,
regularity or analysis upgrade. No regeneration time claim.

`cargo test --profile iter --offline --locked --test nurbs_parent_interfaces
--test native_nurbs_body_views` checks partial overlaps, different degrees,
knots and gauges, eight orientations, invalid inputs, and 50 seeded T-junctions
with transformed copies, order changes and changed controls under the same ID.
