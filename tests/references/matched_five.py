"""One fixed immersed space on the archived and strip-derived domains."""

import argparse
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
from time import monotonic
import zipfile

import numpy as np
from scipy import sparse
import scipy

import physical_thb as mech
from compare_mixed_fem import RESULTS, rebuild, save
from mixed_physical import check_job


def inputs():
    path = RESULTS / "physical-thb/result.json.gz"
    if (
        sha256(path.read_bytes()).hexdigest()
        != "c650a2d7027dda44c28387638e20621fdf8b688432494108f576d89d25236401"
    ):
        raise ValueError("archive changed")
    with gzip.open(path, "rt") as fp:
        old = json.load(fp)
    with zipfile.ZipFile(RESULTS / "crossed-localization/inputs.zip") as z:

        def get(name):
            raw = z.read(name + ".json")
            if sha256(raw).hexdigest() != old["inputs"][name]:
                raise ValueError(name)
            return json.loads(raw)

        body = get("feature")["body"]
        job = get("job")
    check_job(job)
    return old, body, job


def digest(*values):
    h = sha256()
    for a in values:
        a = np.ascontiguousarray(a)
        h.update(str((a.shape, a.dtype.str)).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def per_space(grid, M, F, threshold, out, first):
    frame, masks, lay = grid
    trans, sites = mech.transform(*grid)
    ratio, load = mech.support(frame, M, F, trans)
    if first:
        fixed = mech.constraints(sites, ratio, load, threshold).tocsr()
        fixed.sum_duplicates()
        fixed.sort_indices()
        sparse.save_npz(out / "extension.npz", fixed)
        np.save(out / "ratio.npy", ratio)
    fixed = sparse.load_npz(out / "extension.npz")
    old = np.load(out / "ratio.npy")
    n = sum(map(len, lay["rows"]))
    if n != 26793 or fixed.shape != (len(sites), 21990):
        raise ValueError("unexpected hierarchy")
    sig = dict(
        leaves=n,
        levels=len(masks) - 1,
        scalar_sites=len(sites),
        grid=digest(
            frame["origin"], frame["axes"], frame["h"], frame["n"], *masks, *lay["rows"]
        ),
        extraction=digest(
            sites,
            *(a for op, idx in trans for a in (op.data, op.indices, op.indptr, idx)),
        ),
        extension=digest(fixed.data, fixed.indices, fixed.indptr),
    )
    if first:
        save(sig, out / "space.json")
    if sig != json.loads((out / "space.json").read_text()):
        raise ValueError("trial space changed")
    free = sites[:, 2] >= 0
    return fixed, dict(
        sig,
        threshold_flips=int(
            np.count_nonzero(((old >= threshold) != (ratio >= threshold)) & free)
        ),
        fresh_free_dofs=3 * int(np.count_nonzero((ratio >= threshold) & free)),
        empty_fixed_columns=int(
            np.count_nonzero(free & (old >= threshold) & (ratio <= 0))
        ),
    )


def run(out, bin_dir, domain, q):
    name = f"{domain}{q}"
    old, body, job = inputs()
    original = domain == "earlier"
    first = original and q == 16
    extra = {}
    if original:
        cells = old["sampled_cells"]
    else:
        from matched_charts import charts

        extra["rebuild"] = rebuild(bin_dir / "mixed_moments", out)
        body, cells, extra["plan"] = charts(out / "sections.txt", job)
    kernel = bin_dir / "physical-grid-cells"
    t = monotonic()
    grid = mech.layout(old)
    frame, masks, lay = grid
    M, F, samples = mech.integrate(body, cells, frame, lay, job, q, kernel=kernel)
    t1 = monotonic()
    ext, space = per_space(grid, M, F, old["threshold"], out, first)
    if space["empty_fixed_columns"]:
        raise ValueError("fixed column lost all support")
    if not original:
        extra["volume_check"] = abs(
            sum(m[:, 0].sum() for m in M) / extra["plan"]["volume_mm3"] - 1
        )
        extra["area_check"] = abs(
            sum(a.sum() for a in F) / extra["plan"]["area_mm2"] - 1
        )
        if max(extra["volume_check"], extra["area_check"]) > 1e-7:
            raise ValueError(extra)
    t2 = monotonic()
    sol = mech.compute(
        *grid,
        job,
        M,
        F,
        samples,
        q,
        old["threshold"],
        t,
        fixed_extension=ext,
        kernel=kernel,
    )
    t3 = monotonic()
    if (
        sol["frame"] != old["frame"]
        or sol["thb"] != old["thb"]
        or sol["free_dofs"] != 65970
    ):
        raise ValueError("field layout changed")
    if first:
        u = np.asarray(old["coefficients"])
        extra["relative_coefficient_change"] = np.linalg.norm(
            sol["coefficients"] - u
        ) / np.linalg.norm(u)
        extra["relative_energy_change"] = abs(
            sol["strain_energy_n_mm"] / old["strain_energy_n_mm"] - 1
        )
        if max(extra.values()) > 1e-8:
            raise ValueError(extra)
    with gzip.GzipFile(out / f"{name}.json.gz", "wb", mtime=0) as f:
        f.write(json.dumps(sol, allow_nan=False).encode())
    del sol["coefficients"], sol["thb"], sol["frame"]
    force = np.array(sol["applied_force_n"])
    sol.update(
        space=space,
        imbalance=np.linalg.norm(force + sol["reaction_force_n"])
        / np.linalg.norm(force),
        grid_integration_s=t1 - t,
        space_audit_s=t2 - t1,
        assembly_solve_s=t3 - t2,
        calculation_s=t3 - t,
        backend=os.environ["SCT_THB_DIRECT"],
        numpy=np.__version__,
        scipy=scipy.__version__,
        helper_sha256=sha256(kernel.read_bytes()).hexdigest(),
        pieces=len(cells),
        **extra,
    )
    save(sol, out / f"{name}.json")
    print(name, space, extra, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("bin_dir", type=Path)
    p.add_argument("domain", choices=("earlier", "mixed"))
    p.add_argument("order", type=int, choices=(10, 16))
    args = p.parse_args()
    run(args.out, args.bin_dir, args.domain, args.order)
