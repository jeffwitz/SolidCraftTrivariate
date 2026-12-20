"""Independent menu / trace / cost readback of solver incumbents."""

from pathlib import Path
import json
from math import prod
import sys
from prepare import ROOT


def check(name):
    menus = json.loads(Path(name + "-menus.json").read_text())["plans"]
    links = list(
        map(json.loads, (ROOT / name / "links.jsonl").read_text().splitlines())
    )

    def face(t, k):
        return tuple(n for i, n in enumerate(t) if i != k)

    eligible = [i for i, t in enumerate(menus) if t]
    pairs = {
        k: (a, b, s) for k, (a, b, s) in enumerate(links) if menus[a[0]] and menus[b[0]]
    }
    impossible = []
    for k, ((i, u, _), (j, v, _), swap) in pairs.items():
        left = {face(t, u) for t in menus[i]}
        right = {face(t, v)[:: -1 if swap else 1] for t in menus[j]}
        if left.isdisjoint(right):
            impossible.append(k)
    print(name, len(eligible), len(pairs), "incompatible alone", impossible)
    for f in [Path(name + "-h0.json"), *sorted(Path().glob(name + "-*-h0.json"))]:
        raw = json.loads(f.read_text())
        for stage in ["base", "125", "200", "free"]:
            if stage not in raw:
                continue
            row = raw[stage]
            plan = row["plan"]
            m = row["metrics"]
            assert set(map(int, plan)) == set(eligible)
            assert all(plan[str(i)] in menus[i] for i in eligible)
            cost = sum(prod(t) for t in plan.values())
            assert cost == m["children"] and cost <= (row.get("budget") or cost)
            bad = [
                k
                for k, ((i, u, _), (j, v, _), swap) in pairs.items()
                if face(plan[str(i)], u) != face(plan[str(j)], v)[:: -1 if swap else 1]
            ]
            assert bad == row["conflicts"] and len(bad) == m["remaining"]
            if stage != "base":
                print(
                    f,
                    stage,
                    *[
                        m[k]
                        for k in (
                            "children",
                            "remaining",
                            "fixed",
                            "new",
                            "changed",
                            "sheets",
                            "length",
                            "hops",
                            "mm",
                            "span",
                        )
                    ],
                    [(s["status"], s["dual"]) for s in row["solver"]],
                )


if __name__ == "__main__":
    for name in sys.argv[1:]:
        check(name)
