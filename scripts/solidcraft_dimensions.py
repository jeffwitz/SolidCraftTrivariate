"""Evaluate named design inputs with SolidCraft, never with a second expression parser."""

import json
import subprocess
from fractions import Fraction


def parameters(document, overrides=()):
    args = ["solidcraft-cli", "run", "-", "--in", str(document), "--results"]
    for name, value in overrides:
        args.extend(["--param", f"{name}={value:.6f} mm"])
    result = subprocess.run(
        args,
        input='[{"command":"parameters.list","params":{}}]',
        text=True,
        capture_output=True,
    )
    if result.returncode:
        raise ValueError(
            result.stderr[-600:] or "SolidCraft parameter evaluation failed"
        )
    report = json.loads(result.stdout)[-1]
    if report["cycles"] or report.get("errors"):
        raise ValueError("Corrigez les expressions SolidCraft avant de calculer.")
    return {p["name"]: p for p in report["parameters"] if p["source"] == "user"}


def links(params, uid, source, variant):
    prefix = "IGA " + uid + " "
    owned = [p for p in params.values() if p["comment"].startswith(prefix)]
    if not owned:
        return {}
    expected = json.loads(subprocess.check_output([variant, "--dimensions", source]))
    tags = {p["comment"]: p for p in owned}
    if len(owned) != len(expected) or set(tags) != {d["comment"] for d in expected}:
        raise ValueError("Liaisons des cotes natives incomplètes ou ambiguës.")
    return {d["key"]: tags[d["comment"]] for d in expected}


def drivers(params, linked):
    pending = [p["name"] for p in linked.values()]
    visited = set()
    inputs = []
    while pending:
        name = pending.pop()
        if name in visited:
            continue
        visited.add(name)
        p = params.get(name)
        if not p:
            raise ValueError(f"Dépendance non résolue : {name}")
        if p["uses"]:
            pending.extend(p["uses"])
        elif p["favorite"] and p["unit"] in ("mm", "cm", "m", "in", "ft"):
            inputs.append(dict(key=name, label=name, value=p["value"]))
    return sorted(inputs, key=lambda p: p["key"])


def evaluated(document, source, uid, variant, requested=None):
    original = parameters(document)
    linked = links(original, uid, source, variant)
    if not linked:
        return None
    inputs = drivers(original, linked)
    if requested is None:
        return inputs
    changes = []
    for old, new in zip(inputs, requested, strict=True):
        if old["key"] != new["key"]:
            raise ValueError("Parameter identity changed")
        if old["value"] != new["value"]:
            if (Fraction(str(new["value"])) * 1000000).denominator != 1:
                raise ValueError("Six décimales maximum pour les cotes en mm.")
            changes.append((old["key"], new["value"]))
    if changes:
        updated = parameters(document, changes)
        linked = links(updated, uid, source, variant)
    values = {}
    for key, p in linked.items():
        if p["error"] or p["unit"] not in ("mm", "cm", "m", "in", "ft"):
            raise ValueError("Longueur invalide : " + p["name"])
        values[key] = p["value"]
    return values
