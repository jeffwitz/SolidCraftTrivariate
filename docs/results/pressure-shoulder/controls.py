"""SolidCraft histories and host material check for the two frozen controls."""

import json
from pathlib import Path
import subprocess
import sys

CASES = {"first": (14, 3, 6, 10, 4), "transfer": (18, 4, 8, 12, 6)}
ROOT = Path(__file__).resolve().parents[3]


def history(radius, bore, seat, height, z):
    commands = []
    for i, (r, h, base) in enumerate(
        [(radius, height, 0), (bore, height, 0), (seat, height - z, z)], 1
    ):
        feature = dict(
            type="cylinder",
            base=[0, 0, base],
            axis=[0, 0, 1],
            radius=str(r),
            height=str(h),
            operation="new_body" if i == 1 else "cut",
            id=i,
            suppressed=False,
            name=f"F{i}",
            body_names=["Body1"],
        )
        commands.append({"command": "timeline.add", "params": {"feature": feature}})
    return {"commands": commands}


def prepare(root, builder, freecad):
    for name, args in CASES.items():
        dest = root / name
        dest.mkdir()
        step = dest / "host.step"
        design = dest / "control.sc"
        subprocess.run(
            ["solidcraft-cli", "run", "-", "--quiet", "--save", design],
            input=json.dumps(history(*args)),
            text=True,
            check=True,
        )
        result = subprocess.check_output(
            ["solidcraft-cli", "run", "-", "--in", design, "--out", step, "--results"],
            input='[{"command":"timeline.export_script","params":{}}]',
            text=True,
        )
        (export,) = json.loads(result)
        assert not export["omitted"]
        path = dest / "timeline.json"
        path.write_text(json.dumps(export))
        subprocess.run([builder, path, dest / "native", "--placed"], check=True)
        assert not (dest / "native.contacts.txt").read_text().strip()
        subprocess.run(
            [
                freecad,
                ROOT / "tools/column-elasticity/tests/check_step.py",
                step,
                dest / "native.step",
            ],
            check=True,
        )


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), *sys.argv[2:])
