"""Independent P4/P5 and immersed readback. Run in the NGSolve environment."""

from contextlib import chdir
from hashlib import sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np

RESULTS = Path(__file__).resolve().parents[3] / "docs/results"
REF = RESULTS / "opening-bevel-fit"
DIGESTS = dict(
    line.split()[::-1] for line in (REF / "inputs.sha256").read_text().splitlines()
)
DIGESTS.update(
    {
        "P4.npy": "b34dae83123c09196a8c082f9954ad05c17a525d69aa57e291292d950f19c8d1",
        "P5.npy": "66b5763fbc218acc560f584f13f222fc0ae5ebba52a8947e4a298bb69406e84d",
        "q8.json": "f0e7c5d1a6ad322e56228562aba81aca77f9e081728498bdb6165f9515a76428",
        "0.001.sol": "03c70e0cf6ec11b15366dbab6bd420e510861d86243c7def1d564a4ab076d959",
    }
)


def checked(path, digest=None):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != (digest or DIGESTS[path.name]):
        raise ValueError(f"not a frozen input: {path}")
    return raw


def positions(xyz):
    """Interpolate physical coordinates only, without shifting any ordinal."""
    a, b = xyz
    planes = np.stack([(3 * a + b) / 4, (a + 3 * b) / 4])
    planes[:, 1] = (planes[:, 0] + planes[:, 1]) / 2
    return planes


def fe(tag):
    import fem

    mesh, _, g = fem.system(tag)
    g.vec.FV().NumPy()[:] = np.load(tag + ".npy")
    stress = fem.stress(g, True)
    coords = fem.n.CF((fem.n.x, fem.n.y, fem.n.z))

    def evaluate(points):
        sites = mesh(*points.T)
        if (
            np.any(sites["nr"] < 0)
            or not np.linalg.norm(coords(sites) - points, axis=1).max() < 1.0e-6
        ):
            raise ValueError("missing or inaccurate FEM inverse")
        return stress(sites).reshape(-1, 3, 3)

    return evaluate


def evaluate(tag, fit, host, material):
    if tag.startswith("P"):
        with chdir(fit):
            return fe(tag)
    import physical_thb

    model = json.loads(checked(fit / "q8.json" if tag == "q8" else host / "0.001.sol"))
    evaluator = physical_thb.evaluator(model)
    return lambda x: evaluator(x, material)[1]


def run(folder, fit, host):
    import fem

    fem.n.SetNumThreads(3)
    for name in ["P4.npy", "P5.npy", "L4.msh", "L5.msh", "probes.npz"]:
        checked(fit / name)
    with ZipFile(REF / "inputs.zip") as archive:
        job = archive.read("job.json")
    if sha256(job).hexdigest() != DIGESTS["job.json"]:
        raise ValueError("wrong material input")
    checked(
        REF / "stresses.npz",
        "eacd156572c59e0be551caa54cb59668228a3c297a8b53a96ffdb6745264bcc5",
    )
    checked(
        host / "stresses.npz",
        "73c02bd4e22890a04de21d636ae33253d6af694417bb90c3fb4775062a4cddd8",
    )
    frozen = np.load(REF / "stresses.npz")
    xyz = frozen["xyz"]
    assert np.array_equal(xyz, np.load(fit / "probes.npz")["xyz"])
    new = positions(xyz)
    readers = {
        tag: evaluate(tag, fit, host, json.loads(job)["material"])
        for tag in ("P4", "P5", "q8", "host")
    }
    recovery = {}
    for tag, read in readers.items():
        orig = frozen[tag] if tag != "host" else np.load(host / "stresses.npz")["0.001"]
        test = read(xyz.reshape(-1, 3)).reshape(*xyz.shape, 3)
        recovery[tag] = float(abs(test - orig).max())
        if not recovery[tag] <= 1.0e-7:
            raise ValueError(("reference mismatch", tag, recovery[tag]))
    print("original tensor checks MPa", recovery, flush=True)
    tensors = {
        k: f(new.reshape(-1, 3)).reshape(*new.shape, 3) for k, f in readers.items()
    }
    assert all(np.isfinite(s).all() for s in tensors.values())
    np.savez_compressed(folder / "control.npz", xyz=new, **tensors)
    (folder / "control.json").write_text(
        json.dumps(recovery, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(*(Path(p).resolve() for p in sys.argv[1:]))
