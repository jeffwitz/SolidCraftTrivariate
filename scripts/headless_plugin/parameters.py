"""Run against a copy of an editable native pocket and its companion directory."""

import sys
import runop
from pathlib import Path

root = Path(sys.argv[1])
src = str(root / "source.sc")
_, _, inspect, _ = runop.run(
    src,
    None,
    [
        {
            "command": "plugin.inspect",
            "params": {"path": str(root / "stage/solidcraft-trivariate")},
        }
    ],
    "inspect",
    False,
)
runop.APPROVAL = inspect[0]["approval"]


def host(cmd, **params):
    return {"command": "parameters." + cmd, "params": params}


def perform(source, target, steps, fail=False):
    rc, _, rows, error = runop.run(
        str(root / source),
        str(root / target) if not fail else None,
        steps,
        target.replace(".sc", ""),
    )
    if bool(rc) != fail:
        raise AssertionError((rc, error, str(rows)[-450:]))
    if fail:
        print("refused", str(error)[:200])
        return str(error)
    return rows[-1]


refresh = runop.plugin("refresh-dimensions", {})
p = perform(
    "source.sc", "published.sc", [runop.plugin("publish-dimensions", {}), host("list")]
)
assert {v["name"] for v in p["parameters"] if v["comment"].startswith("IGA ")} == {
    "iga_hauteur",
    "iga_profondeur_1",
    "iga_rayon_1",
    "iga_conge_2",
}
assert all(v["favorite"] for v in p["parameters"] if v["comment"].startswith("IGA "))
edited = perform(
    "published.sc",
    "linked.sc",
    [
        host("change", name="iga_profondeur_1", expression="iga_hauteur / 4"),
        host("change", name="iga_hauteur", expression="6.4 mm"),
        refresh,
    ],
)
assert edited["result"]["updated"] and edited["result"]["parents"] == 5
assert not perform("linked.sc", "reopened.sc", [refresh])["result"]["updated"]
assert "Actualiser" in perform(
    "linked.sc",
    "stale.sc",
    [
        host("change", name="iga_hauteur", expression="7 mm"),
        runop.plugin("simulation-open", {}),
    ],
    True,
)
perform(
    "linked.sc",
    "invalid.sc",
    [host("change", name="iga_rayon_1", expression="100 mm"), refresh],
    True,
)
perform("linked.sc", "duplicate.sc", [runop.plugin("publish-dimensions", {})], True)
