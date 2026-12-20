"""Two parent-relative gates, no substitution of FEM levels or locations."""

from pathlib import Path
import sys
import numpy as np
from axial_score import grade, data
from cubic_score import OLD, global_checks, local
from oracle_score import archive, groups, controls, whole
from mantle_run import CUBIC, verify
from mantle_sites import ORACLE, match

NAMES = tuple(k + f for k in "HA" for f in "0csde")
PANELS = ("old", "fresh", "reserve")
PARENTS = {"d": "c", "e": "s"}


def directional(row, parent, spread):
    gain = [parent[m]["tensor"] - row[m]["tensor"] for m in ("N0", "N1")]
    return dict(
        N0=gain[0],
        N1=gain[1],
        resolved=spread <= 0.05,
        lower=spread <= 0.05 and min(gain) > 0,
        separated=spread <= 0.05 and min(gain) > spread,
    )


def grade_group(group):
    rows = group["results"]
    for k in "HA":
        for child, p in PARENTS.items():
            row = rows[k + child]
            parent = rows[k + p]
            for pair, level in (("N", "N1"), ("L", "L5")):
                gate = grade(group["spread"][pair], row[level], parent[level])
                row[pair + "parent"] = gate
                row[pair + "joint"] = gate if gate != "pass" else row[pair + "gate"]
            row["gain"] = directional(row, parent, group["spread"]["N"]["tensor"])
    return group


def read_fields(root, xyz, load):
    fields = {}
    for name in NAMES:
        fields[name] = {}
        for q in (4, 6):
            with np.load(root / (name + load + str(q) + "-stress.npz")) as f:
                np.testing.assert_array_equal(xyz, f["xyz"])
                fields[name][q] = f["near"], f["u"]
    return fields


def extras(root, load, r):
    table = r["whole"]
    for k in "HA":
        audit = data(root / (k + "-audit.json"))
        for kind, p in PARENTS.items():
            curr = table[k + kind]
            parent = table[k + p]
            initial = table[k + "0"]
            checks = r["checks"][k + kind + load + "6"]
            extra = curr["free"] - parent["free"]
            if extra != 3 * audit["scalars"]:
                raise ValueError("inconsistent free dimension")
            checks["budget"] = extra / parent["free"] <= 0.01
            traction = curr["traction_rms_mpa"]["mantle"]
            target = r["reserve"]["band-adjacent"]["results"][k + kind]
            curr["target"] = dict(
                gate=target["Njoint"],
                separated=target["gain"]["separated"],
                lower=target["gain"]["lower"],
                mantle_vs_parent=traction < parent["traction_rms_mpa"]["mantle"],
                mantle_vs_0=traction < initial["traction_rms_mpa"]["mantle"],
                old_and_fresh=all(
                    g["results"][k + kind]["Njoint"] == "pass"
                    for panel in PANELS[:2]
                    for g in r[panel].values()
                ),
                reserve=all(
                    g["results"][k + kind]["Njoint"] == "pass"
                    for g in r["reserve"].values()
                ),
            )


def analyze(root):
    folders = {"0": OLD, "c": CUBIC, "s": CUBIC, "d": root, "e": root}
    for key in "HA":
        verify(root, key)
    sites = dict(np.load(root / "sites.npz"))
    xyz = sites["xyz"]
    for key in ("fem", "N0P", "N0U", "N1P", "N1U"):
        match(root, key + ".npz")
    np.testing.assert_array_equal(xyz, np.load(root / "fem.npz")["xyz"])
    out = {}
    for load in "PU":
        refs = controls(root, load, len(xyz))
        y = whole(ORACLE, load)
        if not y["accepted"]:
            raise ValueError("reference")
        r = out[load] = global_checks(
            root,
            load,
            y["response"],
            names=NAMES,
            folders=folders,
            pairs=("sc", "cd", "se", "ed"),
        )
        fields = read_fields(root, xyz, load)
        for panel in PANELS:
            r[panel] = {
                g: grade_group(local(xyz, mask, fields, refs))
                for g, mask in groups(sites, panel, PANELS)
            }
            for name in NAMES:
                r["checks"][name + load + "6"]["order_tensor_" + panel] = all(
                    row["results"][name]["order"]["tensor"] < 0.01
                    for row in r[panel].values()
                )
        extras(root, load, r)
    return out


if __name__ == "__main__":
    root = Path(sys.argv[1])
    result = analyze(root)
    archive(root / "scores.json", result, "--check" in sys.argv)
    for load, r in result.items():
        print(
            load,
            "failed",
            [(k, v) for k, t in r["checks"].items() for v, ok in t.items() if not ok],
        )
        print("region spread", " ".join(NAMES))
        for group, row in r["reserve"].items():
            print(
                group,
                "%.3f" % (row["spread"]["N"]["tensor"] * 100),
                " ".join(
                    "%.3f" % (a["N1"]["tensor"] * 100) for a in row["results"].values()
                ),
            )
