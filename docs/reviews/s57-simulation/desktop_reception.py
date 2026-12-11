"""Receive the user journey in a running, isolated SolidCraft desktop.

Start the desktop launcher on an empty document. Use a fresh profile and blank
document for each of the two cases. All design operations below execute over
the connected GUI control socket, including the host's viewport ray picker.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from solidcraft_desktop_smoke import McpClient


def read(path):
    return json.loads(path.read_bytes())


class Desktop:
    height = 5.25
    def __init__(self, profile, port, out):
        self.profile, self.out = profile, out
        if not out.is_relative_to(profile):
            raise ValueError("place the receipt directory under the isolated desktop profile")
        self.client = McpClient(port, dict(os.environ, SOLIDCRAFT_CONTROL_DIR=str(profile/"control")),
                                profile, response_timeout=120)
        self.trace = []
        self.rows = []
        grants = self.command("plugin.grants", {})["grants"]
        self.approval = next(g["package_hash"] for g in grants
                             if g["id"] == "solidcraft-trivariate" and g["status"] == "current")

    def command(self, name, params):
        result = self.client.execute(name, params)
        self.trace.append({"command": name, "params": params, "result": result})
        (self.out/"desktop-trace.json").write_text(json.dumps(self.trace, indent=2))
        return result

    def plugin(self, name, **params):
        path = self.profile / "data/solidcraft/plugins/solidcraft-trivariate"
        value = self.command("plugin.run", dict(path=str(path), approval=self.approval,
                                                entry=name, params=params))["result"]
        return json.loads(value) if isinstance(value, str) else value

    def body(self):
        bodies = self.command("inspect.measure", {})["bodies"]
        assert len(bodies) == 1
        return bodies[0]["name"]

    def build(self, compact):
        assert self.command("inspect.measure", {})["body_count"] == 0
        stock = self.command("sketch.create", {"plane":"XY", "name":"Plaque"})
        self.command("sketch.rectangle.two_point", {"p0":[0,0], "p1":[8,8]})
        self.command("sketch.finish", {})
        self.plugin("extrude", source_feature_id=stock["sketch"], operation="new", height_mm=self.height)
        profile = self.command("sketch.create", {"plane":{"face":[4,4,self.height]},
                                                 "name":"Profil circulaire"})
        self.command("sketch.circle.center", {"center":[4,4], "radius":1})
        self.command("sketch.finish", {})
        self.sketch = profile["sketch"]
        cut = self.plugin("extrude", source_feature_id=self.sketch, operation="cut",
                          height_mm=2 if compact else self.height)
        if compact:
            assert cut["parents"] == 5 and cut["construction"] == "CompactCoons"
            body = self.body()
            rim = []
            for e in self.command("model.edges", {"body":body})["edges"]:
                if all(e.get(key) and abs(e[key][2]-self.height) < 1e-6 and
                       abs(math.hypot(e[key][0]-4, e[key][1]-4)-1) < 1e-5
                       for key in ("start", "end")):
                    rim.append({"type":"edge", "body":body, "index":e["index"]})
            assert rim
            self.plugin("fillet", selection=rim, radius_mm=1/16)
        self.command("view.home", {})

    def boundaries(self):
        results = self.command("view.pick", {"rays":[{"origin":[1,1,-1], "dir":[0,0,1]},
                                                      {"origin":[1,1,7], "dir":[0,0,-1]}]})
        hits = results["hits"]
        assert hits[0]["normal"][2] < -0.99 and hits[1]["normal"][2] > .99
        for hit, entry in zip(hits, ("simulation-support", "simulation-load")):
            item = {"type":"face", "body":hit["body"], "point":hit["point"], "index":hit["face"]}
            self.command("select.set", {"items":[item]})
            assert self.command("selection.get", {})["count"] == 1
            kwargs = {"traction_x":.25, "traction_y":0, "traction_z":-1} if entry.endswith("load") else {}
            self.plugin(entry, selection=[item], **kwargs)
        self.plugin("simulation-material", young_mpa=70000., poisson=.33)

    def calculate(self, engine, expected_parents, label):
        queued = self.plugin("simulation-solve", engine=engine, order=16)
        study = queued["study_id"]
        until = time.monotonic() + 180
        while time.monotonic() < until:
            status = self.plugin("simulation-status")
            if status["state"] == "failed":
                raise RuntimeError(status)
            if status["state"] == "complete":
                receipt = read(self.profile/"simulation-results"/"latest.json")
                assert receipt["study_id"] == study
                assert math.isclose(status["Énergie (N·mm)"], receipt["energy_n_mm"], rel_tol=1e-14)
                assert all(math.isclose(a,b,rel_tol=1e-14,abs_tol=1e-14) for a,b in
                           zip(status["Réaction (N)"], receipt["reactions_n"], strict=True))
                status = receipt
                break
            time.sleep(.8)
        else:
            raise TimeoutError("no finished study in the live SolidCraft session")
        run = Path(status["folder"])
        native = read(run/"feature.json")
        assert hashlib.sha256((run/"feature.json").read_bytes()).hexdigest() == status["revision"][7:]
        assert len(native["body"]["parents"]) == expected_parents
        job = read(run/"job.json")
        assert job["material"] == {"young_mpa":70000., "poisson":.33}
        assert job["loads"][0]["vector_mpa"] == [.25,0.,-1.]
        assert Path(status["vtu"]).is_file()
        host = self.command("inspect.measure", {})["bodies"][0]
        self.rows.append({"case":label, "engine":engine, "parents":expected_parents,
                          "closed": host["closed"], "volume_mm3":host["volume_mm3"], "bbox_mm":host["bbox"],
                          **{k:status[k] for k in ("body_digest", "revision", "study_id", "job_sha256",
                                                   "energy_n_mm", "reactions_n", "free_dofs", "vtu")}})
        (self.out/"studies.json").write_text(json.dumps(self.rows, indent=2))
        self.command("file.save_as", {"path":str(self.out/f"{label}.sc"), "overwrite":True})
        return status

    def close(self):
        self.client.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["pocket", "regular"])
    parser.add_argument("profile", type=Path)
    parser.add_argument("port", type=int)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    desktop = Desktop(args.profile.resolve(), args.port, args.out.resolve())
    try:
        compact = args.case == "pocket"
        desktop.build(compact)
        desktop.boundaries()
        if compact:
            first = desktop.calculate("rust", 5, "poche-conge")
            desktop.plugin("simulation-open", amplification=1000., quantity="von_mises_mpa")
            desktop.plugin("extrude", source_feature_id=desktop.sketch, operation="cut", height_mm=1.5,
                           target_body={"type":"body","name":desktop.body()})
            stale = desktop.plugin("simulation-status")
            assert stale["state"] == "uncomputed", stale
            desktop.boundaries()
            second = desktop.calculate("rust", 5, "poche-conge-modifiee")
            assert first["revision"] != second["revision"] and first["body_digest"] != second["body_digest"]
            assert first["energy_n_mm"] != second["energy_n_mm"]
            desktop.plugin("simulation-open", amplification=250., quantity="displacement_norm_mm")
        else:
            runs = [desktop.calculate(e, 4, "plaque-percee-"+e) for e in ("rust","gismo","mfem")]
            assert len({r["job_sha256"] for r in runs}) == len({r["body_digest"] for r in runs}) == 1
            assert all(abs(r["energy_n_mm"]/runs[0]["energy_n_mm"]-1) < 1e-6 for r in runs)
    finally:
        desktop.close()


if __name__ == "__main__":
    main()
