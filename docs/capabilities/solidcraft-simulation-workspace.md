# SolidCraft Simulation workspace

**Capability.** A French workspace for linear isotropic native elasticity in
SolidCraft 0.63.0. Select **Simulation** in the workspace switcher of a part.
The host owns the viewport, picking, browser, ribbon and parameter dialogs.

1. Choose **Matériau** and set Young’s modulus in MPa and Poisson’s ratio.
2. Select the face(s) to clamp, press **Appuis** and apply.
3. Select the face(s) to load, press **Traction**, set the three components
   in MPa and apply. The coordinates refer to the native body axes.
4. Choose **Calculer**, the engine, quadrature order (1–32 points per
   direction), and h level. At h0 Rust first tries the [physical C¹ grid](physical-grid.md)
   for automatic continuity. Unsupported boundary data or order trigger a
   disclosed preflight choice of fitted Q2. A numerical failure stops the
   study. Explicit h levels use the fitted space within the job's cell budget.
   Clear **Automatic C¹ at compatible interfaces (Rust)** for the C⁰ reference.
   The choice participates in the study digest. A legacy request without the
   flag retains its original C⁰ meaning. The external engines stay C⁰. The
   temporary analysis geometry preserves the native NURBS maps and history.
   Fitted Gauss/Duffy selection follows each certified cell. G+Smo and
   MFEM currently use h0 and their regular polynomial Q2/C0 profile. Each
   engine runs only if installed and admitted.
5. **État** displays the verified status, h level, energy and reactions in the
   **Étude élastique** panel. A host design change clears the panel. **Résultats** opens the
   current solution in FieldCraft. Physical studies include a dimensionless
   equilibrium indicator. Always check refinement before interpreting peaks. The optional ParaView choice opens the same
   VTU. Select fields and set the deformation scale in the post-processor.

The selected faces identify the native body. Other dialogs accept a body
picker and default to the sole body when the design contains exactly one.
Each pick belongs to the current import and its point is verified by
SolidCraft. The authenticated split-edge STEP of the native revision must
reproduce the displayed import data. The adapter maps every presented face
to its native region using the same presentation that produced the STEP.
A merged planar cap keeps the semantic feature shared by its member regions.
A mechanical v1 feature selector denotes **all** faces that own the feature.
A selection is admitted only if its expansion equals the complete selected
set of presented faces, including disconnected pieces. A literal wildcard,
an incomplete group, conflicting support/load groups, foreign bodies, edited
host B-reps and ambiguous body choices are refused. No mesh/STEP face ordinal
is sent to the solver.

Per-revision study selections are disposable files in the approved companion
directory. The CAD document and its immutable native sidecar retain their
existing formats. Changes of material, traction, boundary region or native
revision invalidate the current solution. A CAD edit requires a fresh
selection of support and load faces. An edit confined to the solver choice
uses the same physical job. The plugin and companion check the study identity
again when opening a result. The host cannot start arbitrary processes from
this plugin. External engine availability is reported by the companion.

The exact selection check is independent of parametrization regularity.
Regularity, admissibility and quadrature belong to the selected solver.
See [Rust certified mechanics](rust-polynomial-q2.md). No additional
geometric tolerance is introduced by this adapter.

## Desktop solver installation and equilibrium

Build the kernel and both replay helpers from the same checkout.

```sh
cargo build --release --locked --bin solidcraft-trivariate --example solve_polynomial_native --example prepare_regular_parents
```

When deploying a standalone kernel, copy both helpers into an
`examples/` subdirectory next to the executable. Restart the companion.
With a selected kernel, missing helpers disable the corresponding engines.
Explicit operator overrides (`SOLIDCRAFT_RUST_POLYNOMIAL` and
`SOLIDCRAFT_PREPARE_REGULAR`) take precedence. Mixing revisions can cause a
valid edit to fail when the solver replays the history.

SolidCraft requests `--desktop` for uniform certified Rust Q2 studies.
Its relative reduced equilibrium target is 1e-11. The reference CLI without
that flag keeps 1e-12. On strongly graded cells a recursive CG residual can
be much smaller than the residual recomputed from the stored displacement.
Both paths check the latter and refuse an unconverged solution after 20,000
iterations. Desktop results and receipts retain `target_relative_residual`
and `relative_residual`. This measures linear equilibrium only. Geometry,
quadrature, mechanical discretization and map admission are unchanged.
The flag excludes THB and explicit subdivision counts. Use `--desktop --no-auto-continuity` for uniform C⁰.
