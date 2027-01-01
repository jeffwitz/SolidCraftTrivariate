"""Manifest and fail-closed checks shared by the runner, summaries and tests."""

from pathlib import Path
import hashlib
import json
import math
import shutil

HERE = Path(__file__).resolve().parent
LIMIT = 700000
TET = "Code_Aster TETRA10"


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def case_files(names):
    paths = {p.stem: p for p in (HERE / "cases").glob("*.json")}
    if len(set(names)) != len(names) or not set(names) <= paths.keys():
        raise ValueError(f"unknown or duplicate selection, choose from {sorted(paths)}")
    return [paths[n] for n in names or sorted(paths)]


def levels(case):
    if case.get("tet_uniform_only", False):
        return [(False, float(z)) for z in case["tet"]]
    return [
        (g, round(z * (1.8 if g else 1), 4)) for g in (False, True) for z in case["tet"]
    ]


def expected(case, method):
    if method == "IGA":
        schedule = [(r["resolve"], r["spacing"]) for r in case["iga"]]
    elif method == TET:
        schedule = levels(case)
    else:
        raise ValueError("unexpected method")
    keys = [(s["name"], *level) for s in case["steps"] for level in schedule]
    if not keys or len(set(keys)) != len(keys):
        raise ValueError("empty or duplicated plan")
    return set(keys)


def guard(work, reserve):
    if not math.isfinite(reserve) or reserve <= 0:
        raise ValueError("positive disk reserve (GiB) required")
    free = shutil.disk_usage(work).free
    if free < reserve * (1 << 30):
        raise OSError(f"{free / (1 << 30):.2f} GiB available, reserve {reserve:g} GiB")
    return free


def rows(path):
    vals = []
    with open(path) as src:
        for i, line in enumerate(src, 1):
            if line.startswith("{"):
                vals.append(json.loads(line))
            elif line.strip():
                raise ValueError(f"{path}:{i} unexpected solver output")
    return vals


def vector(values, n):
    if (
        not isinstance(values, list)
        or len(values) != n
        or not all(type(x) in (float, int) and math.isfinite(x) for x in values)
    ):
        raise ValueError(f"expected a finite vector of {n} numbers")


def validate(case, method, records, host_volume, level=None):
    """Treat explicit budget refusals as records, never as solved rows."""
    wanted = expected(case, method)
    if level is not None:
        if method != TET:
            raise ValueError("level is only used for mesh groups")
        wanted = {k for k in wanted if k[1:] == levels(case)[level]}
    if not math.isfinite(host_volume) or host_volume <= 0:
        raise ValueError("invalid host volume")
    for d in records:
        if d.get("case") != case["name"] or d.get("method") != method or "failed" in d:
            raise ValueError(
                f"{case['name']}: unexpected or failed record {str(d)[:180]}"
            )
        if method == TET and type(d["graded"]) is not bool:
            raise ValueError("mesh type")
        key = (
            (d["step"], d["resolve"], d["spacing"])
            if method == "IGA"
            else (d["step"], d["graded"], d["size"])
        )
        if key not in wanted:
            raise ValueError(f"unknown or repeated setting {key}")
        wanted.remove(key)
        if "refused" in d:
            if method != "IGA" or not d["refused"] or "energy" in d:
                raise ValueError("malformed refusal")
            continue
        if type(d["unknowns"]) is not int or d["unknowns"] <= 0:
            raise ValueError("missing displacement count")
        if method == TET and (
            not (0 < d["volume"] < math.inf)
            or abs(d["volume"] / host_volume - 1) > 1e-6
        ):
            raise ValueError("invalid STEP volume")
        if "skipped" in d:
            if (
                method != TET
                or d["unknowns"] <= LIMIT
                or d["skipped"] != "memory"
                or "energy" in d
            ):
                raise ValueError("invalid size exclusion")
            continue
        if any(not (0 < d[k] < math.inf) for k in ("energy", "umax", "volume")):
            raise ValueError(f"invalid solve: {key}")
        if abs(d["volume"] / host_volume - 1) > 1.0e-6:
            raise ValueError(
                f"{key}: operand volume mismatch {d['volume']} versus {host_volume}"
            )
        if len(d["points"]) != len(case["points"]):
            raise ValueError("lost probe")
        for p, x in zip(d["points"], case["points"], strict=True):
            vector(p["at"], 3)
            if math.dist(p["at"], x) > 1.0e-6:
                raise ValueError("probe is elsewhere")
            vector(p["displacement"], 3)
            vector(p["stress"], 6)
        if method == "IGA":
            for k in ("force", "reaction"):
                vector(d[k], 3)
            if math.dist(d["force"], [-v for v in d["reaction"]]) > 1.0e-6 * max(
                1.0, math.hypot(*d["force"])
            ):
                raise ValueError("unbalanced resultants")
    if wanted:
        raise ValueError(f"missing {sorted(wanted)}")
    if level is not None:
        return
    for s in case["steps"]:
        if not any(r["step"] == s["name"] and "energy" in r for r in records):
            raise ValueError(f"no solution of {s['name']}")
