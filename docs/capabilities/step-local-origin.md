# Common integer origin for temporary conforming STEP shells

**Capability.** `NurbsBody::export_step` on a valid native body. Try the
existing world-coordinate cell extraction first. Retry **only** on
`ViewError::Coefficient(NetError::Overflow)`, not a weight, topology,
parameter, extraction, shell or budget error. The second pass uses exactly
the same tensor grid, source restrictions, orientation and closed-shell
checks. It is not available to the solver, to `conforming_view`, or to the
persistent net writer. No new format, rounding rule, tolerance or host path.

## Exact range

Clear denominators and divide by the common content of each **whole**
restricted net. For a primitive homogeneous point `(x,y,z,w)`, `w > 0`,
translation by an integer vector subtracts `o_i * w` from each numerator.
The map and its inverse are integral, so the common content is unchanged.
For each coordinate intersect the following closed intervals over **all**
control points of **all** temporary cells, also intersecting the origin with
signed 64-bit bounds:

    ceil((x_i - i64::MAX) / w) <= o_i <= floor((x_i - i64::MIN) / w)

Reject if a primitive weight exceeds `i64::MAX` or the intersection is
empty. Otherwise use the integer midpoint independently on each axis. This
solves only common integral translations, not general projective rescaling.
Build the shell in this one frame. At emission restore each vertex, curve
pole and surface pole by checked integer addition **before** the usual STEP
floating conversion. The representation placement stays fixed. Refuse on
any failed check; never change a source parent, relax trace equality or
publish a partial shell. Translation preserves material, incidence, map
derivatives and any existing singularities. Analysis remains deferred.

## Checks

`cargo test --profile iter --locked --offline --test native_nurbs_body_views`
at `5281264a`: 15/15. The added deterministic 50 boxes and their transformed
copies force a world-coordinate overflow. Check all emitted sites, including
the unshifted placement, and unchanged native data. A genuine primitive
weight overflow and invalid shells must still refuse atomically.

Exposed P2 development controls, not a held-out test: of 502 entries there
were 17 construction misses and 485 admitted saved bodies. At `95fa4a51`
all 485 conforming exports passed independent Open Cascade volume and
centroid readback against the input polygons. Largest absolute volume
residual: 5.83e-10 mm³ or less. This includes the previously unexportable
`cluster-48` (214 temporary cells, 328003 mm³). At `5281264a` its direct
readback passed and all 485 exports matched the checked files byte for byte
except the STEP exchange timestamp. The 17 misses were not export tests.
This does not revise the failed P2 result or qualify an integration tree.
