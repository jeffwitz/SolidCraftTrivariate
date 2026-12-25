"""Build the width experiment in a fresh directory, never in the plugin tree.

This is a sensitivity test. Widening signed types in an isolated copy also
widens non-control intermediates, so its outputs do not establish ABI or file
compatibility with the ordinary crate. Only exercise the offline diagnostic.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[2]


def build(directory):
    directory = directory.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copyfile(ROOT / name, directory / name)
    for name in ("scripts", "docs"):
        (directory / name).symlink_to(ROOT / name, target_is_directory=True)
    for name in ("src", "tests", "examples"):
        shutil.copytree(ROOT / name, directory / name, ignore=shutil.ignore_patterns("__pycache__"))
        for path in (directory / name).rglob("*.rs"):
            source = path.read_text()
            wide = source.replace("i64", "i128").replace("_UM as u64", "_UM as u128")
            if path == directory / "src/exact/section_bound/prism/rational.rs":
                # Comparing z/w across two coordinates needs twice the storage
                # width. Z is the kernel's existing arbitrary precision type.
                wide = wide.replace("i128::from(", "Z::from(")
            if source != wide:
                path.write_text(wide)
    target = directory / "target"
    env = dict(os.environ, CARGO_PROFILE_ITER_OVERFLOW_CHECKS="true",
               CARGO_TARGET_DIR=str(target))
    subprocess.run(["cargo", "build", "--locked", "--offline", "--profile", "iter",
                    "--example", "layered_section"], cwd=directory, env=env, check=True)
    print(target / "iter/examples/layered_section")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    build(parser.parse_args().directory)
