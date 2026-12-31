"""Replay authored tangent webs in the native reader and the installed host sandbox."""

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


def profiles():
    for key in ("link2equal", "link3flat", "link2rational"):
        plain = read(HERE / (key + ".json"))
        origin = features(plain)[0]["base"][:2]
        flat = transform(plain, 0, *(-x for x in origin))
        for angle in (0, 17, 90):
            yield f"{key}_{angle}", transform(flat, angle, *origin), angle != 17


def bounded_cut(binary, folder, tests, key):
    # A crossing with four smooth corners has many potential chart
    # factorizations. Use the actual guest with its published fuel limit.
    target = folder / key
    export(key, target, read(HERE / (key + ".json")))
    replay = target / "native"
    subprocess.run([binary, target / "source.json", replay], check=True)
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
    expected["expect"]["reply"]["result"]["sketch_contacts"] = proof
    path.write_text(json.dumps(expected))


def exercise(binary, wasm, folder):
    folder.mkdir()
    tests = install(folder, wasm)
    for key in ("cross_0", "cross_17"):
        bounded_cut(binary, folder, tests, key)
    for key, model, exact in profiles():
        target = folder / key
        export(key, target, model)
        source = target / "source.json"
        replay = target / "native"
        subprocess.run([binary, source, replay], check=True)
        proof = read(replay / "sketch-contacts.json")
        declared = sketch_contacts(source)
        assert len(proof) == len(declared) > 0
        assert {(g["line"], g["guide"]) for g in proof} == declared
        assert all(g["exact"] == exact for g in proof)
        name = key + ".sc"
        shutil.copyfile(target / name, tests / name)
        case = read(PLUGIN / "tests/snapshot-timeline.json")
        case.update(design=name, params={})
        moved = len((replay / "changes.tsv").read_text().splitlines()) - 1
        assert moved == (
            0 if exact and not key.startswith("link2rational") else len(proof)
        )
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
            map_regularity="isolated_simple_vertices" if exact else "strict",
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
