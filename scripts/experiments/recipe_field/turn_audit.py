"""Transfer and independent physical samples on the frozen turn refinement."""

from pathlib import Path
from hashlib import sha256
import json
import sys
import numpy as np
from space import load, Space
from graded import PREVIOUS, plan
from jumps import recover
from maps import Field
from compare import data
from nesting import inclusion, peak, uniform
from readout import controls, locate, sample
from reserve import positions


def dump(root, tag, obj):
    (root / (tag + ".json")).write_text(
        json.dumps(obj, indent=2, allow_nan=False) + "\n"
    )


def base(root):
    mesh = load()
    path = PREVIOUS / "L2q6.npz"
    assert (
        sha256(path.read_bytes()).hexdigest()
        == "c2f664d5aef1dc4ff398a77aa1cdb54df78d444911d269975d3d5111662cebf8"
    )
    old = recover(mesh, path)
    levels, info = plan(mesh, old.space.levels)
    record = data(PREVIOUS.parent / "recipe-turn-thb/plan.json")
    assert json.loads(json.dumps(info)) == record == data(root / "plan.json")
    fine = Space(mesh, levels)
    assert fine.nfree == record["free"] and record["max_difference"] == 1
    check = inclusion(old.space, fine)
    check.update(
        pairs=len(mesh.pairs), uniform_free=uniform(Space(mesh, levels * 0), 3)
    )
    print("inclusion", check, flush=True)
    return old, fine, check


def probes(mesh, root):
    raw = controls()["xyz"]
    hold = np.load(root / "control.npz")["xyz"]
    np.testing.assert_array_equal(positions(raw), hold)
    xyz = np.concatenate((raw, hold))
    owner, params, check = locate(mesh, xyz)
    print("inversion", check, flush=True)
    if check["ties"] or check["missing"] or not check["worst_mm"] < 1.0e-9:
        raise ValueError("incomplete or ambiguous physical probe")
    return (owner, params, xyz), check


def run(root, names):
    old, fine, audit = base(root)
    samples, audit["probes"] = probes(fine.mesh, root)
    s = sample(old, *samples)
    target = np.load(PREVIOUS / "stresses.npz")["L2q6"]
    np.testing.assert_allclose(s[:2], target, atol=1.0e-7, rtol=0.0)
    audit["L2_recovery_mpa"] = float(abs(s[:2] - target).max())
    dump(root, "audit", audit)
    np.save(root / "L2q6-stress.npy", s)
    for tag in names:
        with np.load(root / (tag + ".npz")) as state:
            np.testing.assert_array_equal(fine.levels, state["levels"])
            u = state["u"]
        assert (
            u.shape == (fine.n, 3)
            and np.isfinite(u).all()
            and not np.any(u[~fine.free])
        )
        field = Field(fine, u)
        stats = data(root / (tag + "-jump.json"))
        report = peak(field, stats)
        print(tag, report, flush=True)
        dump(root, tag + "-peak", report)
        np.save(root / (tag + "-stress.npy"), sample(field, *samples))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]), sys.argv[2:])
