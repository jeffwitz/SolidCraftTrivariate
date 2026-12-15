"""Generate test-only rational Q2 layer input on a connected two-layer study."""

import argparse
import json
from pathlib import Path
from trace_component import component


def layer(study, index, axis):
    root = study
    body = json.loads((root / "feature.json").read_text())["body"]
    cells = json.loads((root / "solution/result.json").read_text())["sampled_cells"]
    group = component(body, cells[index]["native_parent_id"], axis)
    for i, c in enumerate(cells):
        name = c["native_parent_id"]
        if name in group:
            a, sign = group[name]
            bounds = c["domain"][a]
            if bounds not in ([0, 0.5], [0.5, 1]):
                raise ValueError("two equal layers required")
            if bounds == ([0.5, 1] if sign > 0 else [0, 0.5]):
                yield i, a, int(sign < 0)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", type=Path)
    cli.add_argument("index", type=int)
    cli.add_argument("axis", type=int)
    for row in layer(**vars(cli.parse_args())):
        print(*row)
