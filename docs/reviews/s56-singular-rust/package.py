"""Pack portable inputs, numerical receipts, coefficients and ParaView fields."""

import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from compare import FEATURES, ORDERS


def pack(runs, reception, target):
    digests = {}
    with ZipFile(target, "x", ZIP_DEFLATED, compresslevel=9) as archive:

        def add(key, content):
            blob = content.read_bytes() if isinstance(content, Path) else content
            digests[key] = hashlib.sha256(blob).hexdigest()
            archive.writestr(key, blob)

        add("comparison.json", reception / "comparison.json")
        add("boundary.json", runs / "oracle" / "boundary.json")
        for case, feature in FEATURES.items():
            add(case + "/feature.json", feature)
            for rule, q in ORDERS:
                name = f"{case}-{rule}-{q}"
                sci = runs / "oracle" / name
                rust = runs / name
                if case == "sharp" and rule == "auto":
                    add(f"job-q{q}.json", sci / "job.json")
                data = json.loads((rust / "result.json").read_bytes())
                # Matrix diagnostics can be reproduced for each order. Keep
                # the complete q16 comparison and every solution receipt.
                if q != 16:
                    del data["stiffness"]
                add(
                    name + "/rust.json",
                    json.dumps(data, separators=(",", ":"), allow_nan=False).encode(),
                )
                add(name + "/scipy.json", sci / "result.json")
                if q == 16:
                    add(name + "/scipy-stiffness.npz", sci / "stiffness.npz")
                    add(name + "/scipy-fields.npz", sci / "fields.npz")
                    add(case + "/scipy.vtu", sci / "scipy.vtu")
                    for tag in ("rust", "rust-minus-scipy"):
                        add(
                            case + "/" + tag + ".vtu", reception / case / (tag + ".vtu")
                        )
        archive.writestr("sha256.json", json.dumps(digests, indent=2) + "\n")
    with ZipFile(target) as archive:
        assert archive.testzip() is None
        for key, digest in digests.items():
            assert hashlib.sha256(archive.read(key)).hexdigest() == digest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("runs", "reception", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    pack(args.runs, args.reception, args.output)
