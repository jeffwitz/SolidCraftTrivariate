# Local rectangles on unchanged spans · exploratory protocol

Freeze before new solves. Base a6d96e3f1. Owner-supplied archive
Raffinement_local_M4_M5_pour_Astra.zip, SHA256
48b6620928a258610e727f802c81e837965f90ee8a7f87b52ed915cc3cf306f6.
Known designs and some known outputs. Separate this diagnostic from
the [previous screens](../independent-cycle/protocol.md). No Rust port,
production change, peak stress or convergence claim.

- Check native inputs against the earlier study and replay Claude's
  transfer-based leaf marking at n=6 and three thickness elements.
  M5 development at 2, 1, 0.5 mm and M4 repeat at 2 and 1 mm.
  Include M5 graded-only at 2 mm and five thickness elements at 1 mm
  with transfer. Use 8 Gauss points and check M5 1 mm at 12.
  Retain the same strong elimination and bending symmetry.
- Use the archived cubic FEM on the actual SolidCraft STEP. M5 uses
  the independently refined 0.9 mm short-wall mesh and the 1.5 mm
  probe mesh. M4 uses the 1.5 and 2.0 mm probe meshes. Compare the
  same work, equilibrium, volume, displacement, tensor and von Mises
  quantities at the previously frozen sites. Report M5's six difficult
  probes separately. Keep the 2%, 10%, 1%, 0.1% and 1e-6 screens
  from the earlier work, with successive changes reported separately.
  Do not reinterpret a failed primary gate as a pass.
- For each local mesh count marked and additional leaves, distinct
  native spans changed by marking and closure, extraction width and
  full and reduced free counts. Compare to the original transfer,
  the M5 short-wall grid and a tensor grid containing the same cuts.
  Cross-check against the received solutions where supplied. Record
  discrepancies. Reject uncovered internal contacts, gaps, nonnested
  closure, invalid maps and inconsistent constraints.
- Investigate the two-sided corner risk with exact examples, keeping
  additional held-out tests separate from these known mechanics cases.
  A round cap is a refusal. Do not extrapolate observed termination.
