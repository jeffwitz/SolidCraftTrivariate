"""Negative controls on the development geometry."""

from copy import deepcopy
from native import require
from ties import setup


def check(body):
    def refused(d, reason):
        try:
            setup(d, 1)
        except ValueError as exc:
            require(reason in str(exc), str(exc))
        else:
            raise ValueError(f"accepted damage: {reason}")

    d = deepcopy(body)
    orient = d["interfaces"][0]["orientation"]
    orient["flip_first"] = not orient["flip_first"]
    refused(d, "vertex mismatch")

    d = deepcopy(body)
    d["parents"][0]["controls"][0][3] = 0
    refused(d, "positive extrusion")

    d = deepcopy(body)
    d["interfaces"].pop()
    refused(d, "incomplete side partition")

    d = deepcopy(body)
    d["interfaces"].append(d["interfaces"][0])
    refused(d, "incomplete side partition")

    d = deepcopy(body)
    d["interfaces"][0]["first"]["domain"][1][1] = [1, 2]
    refused(d, "axial extent")
