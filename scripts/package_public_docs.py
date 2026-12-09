#!/usr/bin/env python3
"""Package the static gallery and a complete Sphinx manual as one HTML ZIP.

Default mode requires a completed make docs build; source-only mode keeps
the clearly labelled manual landing page and its external chapter links.
"""
import argparse
from pathlib import Path
import shutil
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "docs/site"
MANUAL = ROOT / "build/manual"
OUT = ROOT / "build/public-html"
ARCHIVE = ROOT / "build/solidcraft-trivariate-html.zip"

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-only", action="store_true",
                        help="include the manual chapter index, not a compiled manual")
    args = parser.parse_args()
    required = ("index.html", "reference/index.html", "reference/native-feature-history.html",
                "reference/current-capabilities.html", "search.html",
                "api/solidcraft_trivariate/index.html")
    if not args.source_only:
        missing = [name for name in required if not (MANUAL / name).is_file()]
        if missing:
            parser.error("build the full manual with make docs first; missing: " + ", ".join(missing))
    if OUT.exists():
        shutil.rmtree(OUT)
    shutil.copytree(SITE, OUT)
    if not args.source_only:
        shutil.rmtree(OUT / "manual")
        shutil.copytree(MANUAL, OUT / "manual")
    for name in ("index.html", "manual/index.html", "project.css",
                 "illustrations/construction-tree.svg"):
        if not (OUT / name).is_file():
            raise SystemExit("Missing site entry: " + name)
    archive = ARCHIVE.with_name("solidcraft-trivariate-html-source.zip") if args.source_only else ARCHIVE
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
        for path in sorted(OUT.rglob("*")):
            if path.is_file():
                z.write(path, path.relative_to(OUT).as_posix())
    print(archive)
    print("Source-only chapter index" if args.source_only else "Complete Sphinx manual and gallery")

if __name__ == "__main__":
    main()
