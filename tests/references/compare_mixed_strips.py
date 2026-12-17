"""Rebuild two authored histories and compare entire private integration streams."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile

from mixed_moments import ARCHIVE


def compare(kernel, folder):
    with zipfile.ZipFile(ARCHIVE) as z:
        doc = json.loads(z.read("feature.json"))
    doc.pop("body", None)
    for name in ("rounded", "plain"):
        src = folder / "history.json"
        src.write_text(json.dumps(doc))
        partial, strips = [
            subprocess.check_output([kernel, src, mode])
            for mode in ("--partial", "--strips")
        ]
        if partial != strips:
            raise ValueError(f"{name} section stream changed")
        print(name, hashlib.sha256(partial).hexdigest())
        doc["edits"].pop()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--kernel", type=Path, required=True)
    with tempfile.TemporaryDirectory() as folder:
        compare(p.parse_args().kernel, Path(folder))
