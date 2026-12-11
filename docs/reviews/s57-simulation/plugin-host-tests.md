# SolidCraft 0.52 plugin host tests

The production compact ZIP (SHA-256 `121b98c196b68af87283cfc0b897536c119c927a96b0b7aab87394507e752045`) was installed into an isolated graphical profile. The connected desktop created the filleted five-parent pocket on a new document and ran Rust at q16. The Simulation workspace shows the reaction components separately and the energy with units. The receipt recorded 438 free DOFs and 0.0026965737961669087 N·mm.

![Simulation workspace and native results panel](simulation-result-panel.png)

The complete development manifest has diagnostic entries beyond the compact user ribbon. We ran `solidcraft-cli plugin test STAGED_PLUGIN --json --require-cases` against both the baseline at `c2156e31` and the S5.7 component with the complete staged test directory. On this workstation the baseline has 29 passed and 33 failed cases. The new component has 36 passed and 33 failed cases. Every historical case has the same pass/fail outcome. The seven added cases passed. This run does not qualify the failed diagnostics.

| Added case | Outcome |
|---|---|
| `simulation-clear (defaults)` | Passed |
| `simulation-load-missing-body` | Passed |
| `simulation-material-missing-body` | Passed |
| `simulation-open-missing-body` | Passed |
| `simulation-solve-missing-body` | Passed |
| `simulation-status-missing-body` | Passed |
| `simulation-support-missing-body` | Passed |

Historical failures present on both components:

- `extrude-active-sketch`
- `extrude-rectangle-spline-opening`
- `face-box-cut`
- `face-box-degree5-cut`
- `face-box-open`
- `insert-result`
- `ribbon-a_minus_b`
- `ribbon-b_minus_a`
- `ribbon-bracket-batch-refusal`
- `ribbon-bracket-chamfer-native`
- `ribbon-bracket-curved-edge-162-chamfer`
- `ribbon-bracket-curved-edge-162-chamfer-0p1mm`
- `ribbon-bracket-curved-edge-162-fillet`
- `ribbon-bracket-curved-edge-162-fillet-0p1mm`
- `ribbon-bracket-curved-edge-167-chamfer`
- `ribbon-bracket-curved-edge-167-fillet`
- `ribbon-bracket-fillet-native`
- `ribbon-bracket-mixed-selection`
- `ribbon-bracket-smooth-seam-refusal`
- `ribbon-bracket-top-rail-single-chamfer-7mm`
- `ribbon-bracket-top-rail-single-chamfer-7mm-strict`
- `ribbon-bracket-top-rails-live-chamfer`
- `ribbon-bracket-top-rails-live-chamfer-7mm`
- `ribbon-bracket-top-rails-live-fillet`
- `ribbon-bracket-top-rails-live-fillet-7mm`
- `ribbon-bracket-two-faces`
- `ribbon-bracket-two-rails`
- `ribbon-drill`
- `ribbon-drill-extrusion`
- `ribbon-intersection`
- `ribbon-union`
- `ribbon-wrong-body`
- `show-sketch-stage`
