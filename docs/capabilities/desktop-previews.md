# SolidCraft construction previews

**Capability.** Open a command in the compact Sketch ribbon and enable
Preview. SolidCraft 0.63 debounces changes and owns the scratch document.
Cancel discards the preview. Run recomputes from the current native operand.
No scratch feature, UUID or geometry is read back as a design input.

The preview uses the host's built-in extrusion, revolution, fillet or
chamfer command. The only host command dispatcher checks the host-reported
preview flag before any such call. These commands remain forbidden in
the ordinary publication path. The preview has no file access, so it
cannot certify a native edit. Its success or failure is not an admission
test. Explicitly select a sketch if the active and latest sketches differ.

| Command | Native choices | Limits |
| --- | --- | --- |
| Extrude | New, add, remove, automatic. New bodies support forward, reverse, symmetric total length, or two depths, plus a signed start offset. | Through all uses the current section height for native end-face cuts. Lateral cuts still require a depth. Use New for independent placement. |
| Revolve | X or Y axis, offset, full or partial sweep | Preview follows a fixed right-hand axis (+X or −Y). For profiles on the opposite side, a partial turn can appear on the other side. Apply sweeps toward +Z. |
| Fillet | Radius, selected edges or native contour | Contour preview follows a closed, unbranched edge loop on one horizontal cap. All picks must belong to it. Native chains and grouped edges can differ from host edges. |
| Chamfer | Equal distances, or second setback on native section history | Flip exchanges the two setbacks. Set the second distance to zero for equal setbacks. Native order follows the two incident design faces. |

The tangent-chain option belongs to legacy stock treatments. Its default
is on. Native histories retain their own selection and contour rules.
The option is declared explicitly because conditional fields activate
SolidCraft's strict input validation, including calls made from scripts.

For a sketch at elevation zero, depth D and offset S, the axial ranges
are [S,S+D], [S−D,S], [S−D/2,S+D/2] and [S−D₂,S+D].
A shifted XY ring section is a static native body. Its homogeneous
controls become (wx,wy,wz+Sw,w), exactly on the quantized input.
The same translation acts on every parent. Translation preserves
coverage, orientation, derivatives and any singular sets. This adds
no new mechanical admission rule. Invalid heights, overflow or unsupported
embedded edges refuse. The original unshifted history route remains available.

Variable radii, thin walls, draft, termination by arbitrary surfaces and
advanced corner blends are outside this contract. The plugin does not
publish an ordinary host operation as a trivariate edit.

Run `cargo test --test placed_section` for the seeded placement check.
Use the plugin host cases and `scripts/check_compact_ribbon.py` for the
desktop flow including Cancel, Run, save and independent reopening.
