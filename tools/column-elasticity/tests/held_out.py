"""Private local review. Only anonymous slot numbers and fixed labels leave this program."""

import collections
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def call(args, payload=None):
    return subprocess.run(
        args, input=payload, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=600
    )


def refused(error):
    s = error.lower()
    for message, category in [
        (b"vertical unit axis", "other-axis"),
        (b"fillet", "fillet"),
        (b"chamfer", "chamfer"),
        (b"revolve", "revolution"),
        (b"spline", "curve"),
        (b"lines, arcs", "curve"),
        (b"cost {", "cost-limit"),
        (b"irrational", "intersection"),
        (b"tangen", "tangency"),
        (b"coefficient", "storage"),
        (b"overflow", "storage"),
        (b"step ", "intake"),
        (b"column ", "partition"),
    ]:
        if message in s:
            return category
    return "unclassified-refusal"


def evaluate(design, root):
    reply = call(
        [
            "solidcraft-cli",
            "run",
            "-",
            "--in",
            design,
            "--out",
            root / "host.step",
            "--results",
        ],
        b'[{"command":"timeline.export_script","params":{}}]',
    )
    if reply.returncode:
        return "host-refusal"
    (export,) = json.loads(reply.stdout)
    if export.get("omitted"):
        return "incomplete-history"
    history = root / "timeline.json"
    # Keep the original decimal lexemes of the single command response.
    raw = reply.stdout.strip()
    if not raw.startswith(b"[") or not raw.endswith(b"]"):
        return "host-refusal"
    history.write_bytes(raw[1:-1])
    native = call(
        [os.environ["SCT_WIDE_COLUMNS"], history, root / "native", "--placed"]
    )
    if native.returncode:
        return refused(native.stderr) if native.returncode == 1 else "execution-error"
    if (root / "native.contacts.txt").read_text().strip():
        return "moved-needs-independent-check"
    compare = call(
        [
            os.environ["SCT_FREECAD_PYTHON"],
            Path(__file__).with_name("check_step.py"),
            root / "host.step",
            root / "native.step",
        ]
    )
    if compare.returncode or not compare.stdout.strip().endswith(
        b"host comparison passed"
    ):
        return "material-check-unresolved"
    return "verified"


def main(args):
    if len(args) != 8 or len(set(map(os.path.realpath, args))) != 8:
        sys.exit("Reserve eight distinct saved designs.")
    totals = collections.Counter()
    for slot, design in enumerate(args, 1):
        try:
            with tempfile.TemporaryDirectory() as work:
                verdict = evaluate(design, Path(work))
        except subprocess.TimeoutExpired:
            verdict = "timeout"
        except Exception:
            verdict = "execution-error"
        totals[verdict] += 1
        print(slot, verdict, flush=True)
    print(json.dumps(totals, sort_keys=True))
    return int(totals["verified"] != len(args))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
