"""Transfer only fixed box domains and singular strata, never displacements."""

from pathlib import Path
import json
from run import inputs


def transfer(boxes, archive):
    fields = ("rails", "singular_vertex", "singular_corners")
    output = []
    for box, previous in zip(boxes, archive, strict=True):
        if set(box) != {"native_parent_id", "domain"} or any(
            previous[k] != v for k, v in box.items()
        ):
            raise ValueError("incompatible parent restrictions")
        if "rails" not in previous:
            raise ValueError("missing singularity metadata")
        output.append(dict(box, **{k: previous[k] for k in fields if k in previous}))
    return {"sampled_cells": output}


if __name__ == "__main__":
    inputs()
    data = transfer(
        json.loads(Path("cells.json").read_text()),
        json.loads(Path("fitted.json").read_text())["sampled_cells"],
    )
    Path("chord/auto.json").write_text(json.dumps(data))
