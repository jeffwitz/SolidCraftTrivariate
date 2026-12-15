"""Exact sparse kernel of synchronized Bezier log-speed constraints."""
import argparse
import json
from pathlib import Path


def axes(region):
    return [i for i in range(3) if i != region["axis"]]


def directions(body):
    """Signed graph rows x_i - sign*x_j = 0, plus pins x_i = 0."""
    if body["embedded_edges"]:
        raise ValueError("embedded landmarks require explicit transport")
    graph = {}
    pinned = set()
    for parent in body["parents"]:
        for i, degree in enumerate(parent["degrees"]):
            key = parent["id"], i
            graph[key] = []
            if parent["knots"][i] != [[0, 1]]*(degree+1) + [[1, 1]]*(degree+1):
                pinned.add(key)

    def coordinates(face):
        keys = []
        for axis, domain in zip(axes(face), face["domain"], strict=True):
            key = face["parent"], axis
            if domain != [[0, 1], [1, 1]]:
                pinned.add(key)
            keys.append(key)
        return keys

    for boundary in body["boundary_regions"]:
        coordinates(boundary["region"])
    for link in body["interfaces"]:
        a, b = map(coordinates, (link["first"], link["second"]))
        orientation = link["orientation"]
        if orientation["swap"]:
            b.reverse()
        for i, flip in enumerate(("flip_first", "flip_second")):
            sign = -1 if orientation[flip] else 1
            graph[a[i]].append((b[i], sign))
            graph[b[i]].append((a[i], sign))

    visited = set()
    for key in sorted(graph):
        if key in visited:
            continue
        signs = {key: 1}
        todo = [key]
        fixed = False
        while todo:
            current = todo.pop()
            fixed |= current in pinned
            for other, sign in graph[current]:
                value = signs[current]*sign
                if other in signs:
                    fixed |= signs[other] != value
                else:
                    signs[other] = value
                    todo.append(other)
        visited.update(signs)
        if not fixed:
            yield signs


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("feature", type=Path)
    body = json.loads(cli.parse_args().feature.read_text())["body"]
    print(json.dumps([[[p, i, s] for (p, i), s in mode.items()]
                      for mode in directions(body)]))
