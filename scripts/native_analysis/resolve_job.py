"""Resolve semantic selectors of a mechanical job on complete exterior NURBS sides."""
import argparse
import hashlib
import json
from itertools import product
from pathlib import Path


def on_plane(parent, axis, upper, plane):
    if plane is None:
        return True
    coord, value = plane["axis"], plane["coordinate_mm"]
    if coord not in range(3) or type(value) is not int:
        raise ValueError("expected an axis and integer plane coordinate in mm")
    shape = parent["shape"]
    indices = [range(n) for n in shape]
    indices[axis] = [shape[axis] - 1 if upper else 0]
    for i, j, k in product(*indices):
        h = parent["controls"][(i * shape[1] + j) * shape[2] + k]
        if h[coord] != h[3] * value:
            return False
    return True


def resolve(body, geometry, boundary, job):
    if job["schema"] != "solidcraft_mechanical_job_v1":
        raise ValueError("expected a v1 mechanical job")
    parents = {p["id"]: p for p in body["parents"]}
    maps = {p["native_parent_id"]: p for p in geometry["parents"]}
    exterior = {(s["gismo_id"], s["axis"], s["upper"]) for s in boundary["external_sides"]}
    def sides(selector):
        found = set()
        for region in boundary["design_boundary_regions"]:
            if selector["feature"] not in ("*", region["feature"]):
                continue
            s = region["side"]
            name, axis, upper = s["native_parent_id"], s["axis"], s["upper"]
            p = maps[name]
            if not on_plane(parents[name], axis, upper, selector.get("plane")):
                continue
            if (s["gismo_id"], axis, upper) not in exterior or s["gismo_id"] != p["gismo_id"]:
                raise ValueError("inconsistent exterior patch identity")
            if s["domain"] != [d for a, d in enumerate(p["active_domain"]) if a != axis]:
                raise ValueError("partial boundary selection requires a restricted analysis view")
            found.add((s["gismo_id"], "uvw"[axis] + str(int(upper))))
        if not found:
            raise ValueError(f"empty mechanical face selection: {selector}")
        return sorted(found)
    result = {}
    for kind, field in (("supports", "components"), ("loads", "vector_mpa")):
        result[kind] = []
        for entry in job[kind]:
            if set(entry) != {"select", field}:
                raise ValueError(f"unsupported {kind} entry")
            for patch, side in sides(entry["select"]):
                result[kind].append({"patch": patch, "side": side, field: entry[field]})
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("body", "geometry_map", "boundary_map", "job", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    inputs = (args.body, args.geometry_map, args.boundary_map, args.job)
    result = resolve(*(json.loads(path.read_text()) for path in inputs))
    result["job_sha256"] = hashlib.sha256(args.job.read_bytes()).hexdigest()
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
