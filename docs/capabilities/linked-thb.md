# Live fitted crossed-sketch study

Kind: Capability. Explicit research adapter. Extend the [J3-R path](recipe-hex.md)
and the native study editor. Never select immersion, an archived field, or a
simplified solid. Not an accuracy, speed, or CAD identity claim.

Input is one replayable native revision and a displacement job. Require the
complete rectangular +Z extrusion, through cubic, blind cubic from the low-Y
side, upper peripheral round and equal lateral opening setbacks in the supported
frame and order. The existing rail, envelope, crossing and clearance proofs
apply unchanged. No arbitrary STEP, second target, other history, altered
semantic face, or partial load. Fix the complete start cap and load the
remaining planar end cap with a nonzero constant vector. Positive E and
−1 < ν < 1/2. Reject invalid or extra controls before solving. No assertion
elision. Use QUANTUM and existing certified APPROX support rules, exact
oriented joins and positive closed-map Jacobians with κ₂ ≤ 50. The [shared profile](canonical-crossing.md) verifies the generated
maps against the stored native lattice and solves on the latter's exact
restrictions. A study snapshot of `feature.json` is the same revision, not
a second parameterization. No separate `hex.jsonl.gz` is accepted there.
The earlier unpaired profile still generates maps from the recipe rather
than using its older parents. Neither is a fallback for the other.

Reassemble the affine-corrected conforming quadratic space. L0–L3 are local
levels, not regular h subdivisions. L1 marks walls, bevel and floor; L2
uses this study's q4 L1 traction defects; L3 adds the existing turning and
face-grading rule. Final q4 or q6. Retain the independent sketch volume,
floor and planar area vetoes, affine check, support, residual, equilibrium,
continuity and finite-field checks. Point stresses are one-sided samples,
not certified peaks. Bind the display to the native SHA, physical job,
level, generated rational nets, field coefficients and VTU. Never commit
changes to the input document from the analysis editor.

Exercise changed geometry and physics, malformed edits, stale identity,
unsupported jobs, worker failures and field readback. At least 50 seeded
load/material and transformed chart checks in addition to the documented
full solves. These are adapter tests, not 50 new geometry families.

## Use and inspect

[Install the matched package and launch a dedicated profile](../rtd/how-to/solidcraft-fieldcraft.rst#recompute-a-crossed-opening-with-fitted-thb).
The form reuses `simulation-solve` without changing the grants or adding a
33rd command. The host writes the ordered request and the current selection.
The companion checks the request digest on the serialized bytes, hashes the
referenced native file and audits its reconstruction before dispatch. It
advertises only `fitted-thb` in this profile. Use one job at a time; the
worker takes a nonblocking per-user lock, uses at most 30,000 macro cells
and refuses more than 450,000 free DOFs. A native `--tree` session, an
immersed solve and a frozen `fitted_view.py` readback are **not** this path.

A SolidCraft run is a child of `PROFILE/simulation-results`, with
`latest.json` pointing at it. `--open-current PROFILE PART.sc` requires the
saved file, its companion revision, the matching active study and the
completed result. This does not track unsaved changes in another window.
`--open-fitted RUN_FOLDER` deliberately reopens a named historical or
detached run as its **own** design, not as the current SolidCraft document.
Keep the run folder at its original path. It includes the job, certified
control nets, displacement coefficients, indicator data, audit, VTU and
FieldCraft archive. Saved views use private copies. FieldCraft edits are
separate variants under `~/solidcraft-artifacts/FieldCraft-IGA`. The user
must solve and explicitly show the new result after changing parameters.

## Integration checks

Use the prerequisites in the guide, a built Rust CLI and release examples,
and the patched FieldCraft CLI. From the repository root:

```bash
export D=$PWD/scripts/experiments/recipe_field H=$PWD/scripts/experiments/recipe_hex
export PYTHONPATH=$D:$H:$PWD/scripts:$PWD/scripts/headless_plugin:$PWD/scripts/experiments:$PWD/tests:$PWD
export FIELDCRAFT_EXTERNAL_CLI=$HOME/.local/share/solidcraft-trivariate/fieldcraft-post/bin/fieldcraft-cli
python3 -m unittest test_fitted_study test_fitted_view test_live_thb test_native_simulation_bridge \
    test_solidcraft_compact_desktop test_study_tree test_field test_graded test_native_fieldcraft_archive
python3 -m unittest test_physical_default test_physical_grid
python3 -m unittest test_crossing_desktop
```

Only for a **completed nominal pressure L3 Gauss 6** run, set `RUN` to its
absolute folder path. As a *post-solve regression*, use the repository's
frozen data to check the levels, independent field re-evaluation on its 17,792
one-sided tensors and the saved archive. Neither FieldCraft nor a new solve
requires these reference files. Never compare a changed part to this field.

```bash
python3 - "$RUN" <<'PY'
import sys
from pathlib import Path
import numpy as np
from cross_archive import cells
from fitted_solve import physics
from fitted_study import read_json, verify
from fitted_view import HEX_SHA, RESULTS, sample
from maps import Field
from space import Mesh, Space
from turn_audit import probes
run = Path(sys.argv[1]).resolve()
f = read_json(run / 'fitted.json')
print(verify(f, run / 'feature.json', run / 'job.json', 3, f['study_id']))
np.testing.assert_equal(f['geometry_sha256'], HEX_SHA)
ref, new = np.load(RESULTS / 'Tq6.npz'), np.load(run / 'solution.npz')
np.testing.assert_array_equal(new['levels'], ref['levels'])
np.testing.assert_allclose(new['u'], ref['u'], atol=1e-10, rtol=0)
if f.get('native_parents'):
    from cross_native import compile_native
    assert not (run / 'hex.jsonl.gz').exists()
    _, nets, _ = compile_native(read_json(run / 'feature.json'), replay=True)
    mesh = Mesh(nets)
else:
    mesh = Mesh(b for b, _ in cells(run / 'hex.jsonl.gz', HEX_SHA))
field = Field(Space(mesh, new['levels']), new['u'], physics(read_json(run / 'job.json'))[0])
points, _ = probes(mesh, RESULTS)
stress = sample(field, *points)
expected = np.load(RESULTS / 'stresses.npz')['Tq6']
print(stress.shape, np.max(abs(stress - expected)))
np.testing.assert_allclose(stress, expected, atol=1e-7, rtol=0)
PY
```

Historical unpaired desktop reception on the two audited copies (SHA-256 of the .sc files):

- 40 mm: `f4b35263416561950778f6b70ab5a89421abcaf70784f7a9499477d9c702c56e`.
  The plugin requested L3/q6. The standalone worker rebuilt 6,574 hexes,
  18,354 joins and 49,218 spans without the repository archives. 375,660
  free DOFs; 1.89491592846 N mm. Same levels as the archived run, maximum
  absolute stress component difference below 2.4e-12 MPa. This checks
  reproduction, not agreement with FEM or a certified stress maximum.
- 39 mm: `6b5f340a8aae2368454a40079f45c1d10b598e2fb616766c513f32a5e33e386d`.
  The regenerated geometry stream has SHA-256
  `b9daadb99e1915c63fa8e1da48221cfb6917da7b6497d527c985edbfdee18ef2`;
  L3/q6 from the changed revision has 49,204 spans and 375,333 free DOFs,
  1.86511675509 N mm. The installed plugin also ran L0/q4. Starting from the
  nominal editor snapshot, the solve command with depth 39 and E doubled
  recovered the latter geometry and L0/q4 reaction, halving the energy.
  Checked reopening the inputs separately. The 39 mm solution is not current
  for the 40 mm document.
