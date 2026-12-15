"""Install the fixed experimental rail entry point for desktop Rust solves."""

import json
from pathlib import Path
import shutil
import subprocess

root = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    build = subprocess.run(
        [
            "cargo",
            "test",
            "--lib",
            "--no-run",
            "--profile",
            "iter",
            "--message-format=json",
        ],
        cwd=root,
        stdout=subprocess.PIPE,
        check=True,
        text=True,
    )
    binaries = [
        m["executable"]
        for m in map(json.loads, build.stdout.splitlines())
        if m.get("executable") and m["target"]["name"] == "solidcraft_trivariate"
    ]
    (binary,) = binaries
    entry = "mechanical_job::polynomial::local_weight_probe::local_weight_solve"
    if (
        entry + ": test"
        not in subprocess.check_output([binary, "--list"], text=True).splitlines()
    ):
        raise RuntimeError("Missing rail worker entry point")
    path = root / "target/release/rail-worker"
    path.parent.mkdir(exist_ok=True, parents=True)
    shutil.copy2(binary, path.with_suffix(".new")).replace(path)
    print(path)
