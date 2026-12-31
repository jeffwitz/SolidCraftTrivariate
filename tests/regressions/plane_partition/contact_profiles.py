"""Open real SolidCraft documents with the default companion and no opt-in."""
import json
from pathlib import Path
import shutil
import subprocess
import sys

from contact_exports import PLUGIN, install
from tangent_profiles import HERE, SHAPES, read
from drawing import export, transform


def exercise(wasm, folder):
    folder.mkdir()
    tests = install(folder, wasm)
    records = dict(
        body="transition.body.json",
        step="transition.step",
        timeline="transition.timeline.json",
        changes="transition.changes.tsv",
        vertices="transition.vertices.txt",
    )
    for shape in SHAPES:
        for angle in (0, 17, 90):
            key = f"{shape}_{angle}"
            source = read(HERE / f"{shape}_{17 if angle == 17 else 0}.json")
            name = key + ".sc"
            export(key, folder / key, transform(source, 90 if angle == 90 else 0))
            shutil.copyfile(folder / key / name, tests / name)
            case = read(PLUGIN / "tests/snapshot-timeline.json")
            case.update(design=name, params={})
            expected = dict(
                analysis_copy=True, analysis_admitted=False,
                host_verified=False, cad_operand_updated=False,
                construction="column_transition",
                map_regularity="simple_contact_rails",
                displaced_contacts=0,
                singular_span_vertices=[],
            )
            case["expect"] = dict(
                files=["companion/timeline.json"] + [
                    "companion/" + file for file in records.values()
                ],
                reply=dict(result={**expected, **records}),
                model=dict(body_count=1),
            )
            (tests / f"contact-{key}.json").write_text(json.dumps(case))
    subprocess.run(
        [
            "solidcraft-cli", "plugin", "test", tests.parent,
            "--require-cases", "--out", folder / "results",
        ],
        check=True,
    )


if __name__ == "__main__":
    exercise(*(Path(v).resolve() for v in sys.argv[1:]))
