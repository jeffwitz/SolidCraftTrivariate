"""Reproduce the Rust notice inventory from locked registry packages."""
import argparse
import json
from pathlib import Path
import subprocess
import tomllib

ROOT = Path(__file__).resolve().parents[1]
PACKAGES = (".", "scripts/figures/kernel_data", "plugins/solidcraft-trivariate")
MIT_OPTIONS = {
    "MIT", "MIT OR Apache-2.0", "Apache-2.0 OR MIT", "MIT/Apache-2.0",
    "MIT OR Apache-2.0 OR BSD-1-Clause",
    "Apache-2.0 WITH LLVM-exception OR Apache-2.0 OR MIT", "Unlicense OR MIT",
}


def notices(package):
    folder = Path(package["manifest_path"]).parent
    expression = package["license"]
    if expression == "MIT" and not (folder / "LICENSE-MIT").is_file():
        names = ["LICENSE"]
    elif expression in MIT_OPTIONS:
        names = ["LICENSE-MIT"]
    elif expression == "(MIT OR Apache-2.0) AND Unicode-3.0":
        names = ["LICENSE-MIT", "LICENSE-UNICODE"]
    elif expression in {"Zlib", "BSD-3-Clause"}:
        names = ["LICENSE"]
    else:
        raise ValueError(f"Review {package['name']} license: {expression}")
    for name in names:
        text = (folder / name).read_text(encoding="utf-8").strip()
        yield "\n".join(line.rstrip() for line in text.splitlines())


def inventory():
    allowed = {(ROOT / sub).resolve() for sub in PACKAGES}
    groups = {}
    for folder in sorted(allowed):
        raw = subprocess.check_output(
            ["cargo", "metadata", "--locked", "--format-version", "1"], cwd=folder
        )
        for p in json.loads(raw)["packages"]:
            if Path(p["manifest_path"]).parent.resolve() in allowed:
                continue
            if p["source"] != "registry+https://github.com/rust-lang/crates.io-index":
                raise ValueError(f"Review source of {p['name']}")
            for text in notices(p):
                groups.setdefault(text, set()).add(f"{p['name']} {p['version']}")
    return "".join(
        ", ".join(sorted(names)) + "\n\n" + text + "\n\n"
        for text, names in sorted(groups.items(), key=lambda entry: sorted(entry[1]))
    ).rstrip() + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for sub in (*PACKAGES, "scripts/fieldcraft_iga_bridge"):
        manifest = ROOT / sub / "Cargo.toml"
        if tomllib.loads(manifest.read_text())["package"].get("license") != "MIT":
            raise ValueError(f"Check project license in {manifest}")
    output = ROOT / "RUST-NOTICES.txt"
    data = inventory()
    if args.write:
        output.write_text(data, encoding="utf-8")
    elif output.read_text(encoding="utf-8") != data:
        raise SystemExit("Review dependencies and regenerate RUST-NOTICES.txt")


if __name__ == "__main__":
    main()
