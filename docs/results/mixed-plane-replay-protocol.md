# Fixed replay after the grid-plane occupancy repair

Keep [the original protocol](mixed-support-fem-protocol.md) and its
[refused run](mixed-support-fem.md) at eca57208. We know the outcomes of
all previously completed fields. No validation on a new case is claimed.
A diagnostic identified roundoff on constant integer rails in the refused
local 15 pair. The exact material check now agrees with quadrature occupancy
before assembly. Repeat the entire comparison with the same driver, cached
reference tensors, geometry, grids, load, solver and gates. Retain any new
refusals. Report the previously unavailable local 15 result as a follow-up
and check the profile changes of the prior fields. Nothing in this replay
changes the original decisions or qualifies the desktop solver.
