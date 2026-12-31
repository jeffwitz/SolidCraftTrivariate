"""Replay authored tangent webs in the native reader and the installed host sandbox."""

from fractions import Fraction
from math import degrees, atan2
import json
from pathlib import Path
import shutil
import subprocess
import sys

from replay import read
from drawing import export, features, transform
from contact_exports import PLUGIN, add, install
from same_plan import sketch_contacts
from tangent_profiles import HERE
from covered import DRAWING, guided
from windows import model, oriented


def profiles():
    for key in ("link2equal", "link3flat", "link2rational"):
        plain = read(HERE / (key + ".json"))
        origin = features(plain)[0]["base"][:2]
        flat = transform(plain, 0, *(-x for x in origin))
        for angle in (0, 17, 90):
            yield f"{key}_{angle}", transform(flat, angle, *origin), angle != 17, 0
    for angle in (0, 17):
        for key in ("equal_window", "eye_window"):
            exact = angle == 0 and key == "equal_window"
            yield f"{key}_{angle}", oriented(model(key), angle), exact, 8
    for angle in (0, degrees(atan2(3, 4)), 17):
        yield (
            f"covered_{round(angle)}",
            transform(guided(read(DRAWING)), angle),
            angle != 17,
            8,
        )


def construct(binary, folder):
    source, replay = folder / "source.json", folder / "native"
    reply = subprocess.run(
        [binary, source, replay], check=True, text=True, stdout=subprocess.PIPE
    )
    print(reply.stdout, end="", flush=True)
    assert read(source) == read(replay / "placed.timeline.json")
    (replay / "overview.tsv").write_text(reply.stdout)
    return replay, reply.stdout.strip().split("\t")[-1]


def bounded_cut(binary, folder, tests, key):
    # A crossing with four smooth corners has many potential chart
    # factorizations. Use the actual guest with its published fuel limit.
    target = folder / key
    export(key, target, read(HERE / (key + ".json")))
    replay, bound = construct(binary, target)
    records = (replay / "placed.contacts.txt").read_bytes()
    sizes = [
        (replay / f"placed.{suffix}").stat().st_size for suffix in ("body.json", "step")
    ]
    proof = read(replay / "sketch-contacts.json")
    assert len(proof) == 8 and all(not row["closing"] for row in proof)
    assert records
    name = f"{key}.sc"
    add(
        tests,
        (name, (target / name).read_bytes(), sizes, len(records.splitlines()), records),
    )
    path = tests / f"review-{key}.json"
    expected = read(path)
    expected["expect"]["reply"]["result"].update(
        sketch_contacts=proof, profile_bound_mm=None if bound == "-" else bound
    )
    path.write_text(json.dumps(expected))


def exercise(binary, wasm, folder):
    folder.mkdir()
    tests = install(folder, wasm)
    for key in (
        "cross_0",
        "cross_17",
        "cut_fitted_arc",
        "cut_fitted_right",
        "cut_short_arc",
    ):
        bounded_cut(binary, folder, tests, key)
    for key, source_model, exact, joints in profiles():
        target = folder / key
        export(key, target, source_model)
        source = target / "source.json"
        replay, bound = construct(binary, target)
        proof = read(replay / "sketch-contacts.json")
        declared = sketch_contacts(source)
        guides = [g for g in proof if "line" in g]
        assert len(guides) == len(declared) > 0
        assert len(proof) == len(declared) + joints
        assert {(g["line"], g["guide"]) for g in guides} == declared
        assert all(g["exact"] == exact for g in guides)
        if joints:
            assert all(not g["closing"] for g in proof if "first" in g)
        name = key + ".sc"
        shutil.copyfile(target / name, tests / name)
        case = read(PLUGIN / "tests/snapshot-timeline.json")
        case.update(design=name, params={})
        moved = len((replay / "changes.tsv").read_text().splitlines()) - 1
        radial = key == "covered_17"
        if radial:
            assert len(guides) == 1 and 0 < Fraction(
                guides[0]["radius_bound_mm"]
            ) <= Fraction(bound)
        else:
            assert all("radius_bound_mm" not in g for g in guides)
        stationary = radial or (exact and not key.startswith("link2rational"))
        assert moved == (0 if stationary else len(guides))
        records = [
            "timeline.json",
            "transition.body.json",
            "transition.step",
            "transition.changes.tsv",
            "transition.vertices.txt",
        ]
        expected = dict(
            analysis_copy=True,
            analysis_admitted=False,
            host_verified=False,
            cad_operand_updated=False,
            construction="column_transition",
            map_regularity="isolated_simple_vertices" if exact or radial else "strict",
            profile_bound_mm=None if bound == "-" else bound,
            displaced_contacts=moved,
            sketch_contacts=proof,
        )
        case["expect"] = dict(
            files=["companion/" + file for file in records],
            reply=dict(result=expected),
            model=dict(body_count=1),
        )
        (tests / f"guide-{key}.json").write_text(json.dumps(case))
    subprocess.run(
        [
            "solidcraft-cli",
            "plugin",
            "test",
            tests.parent,
            "--require-cases",
            "--out",
            folder / "results",
        ],
        check=True,
    )


if __name__ == "__main__":
    exercise(*(Path(v).resolve() for v in sys.argv[1:]))
