#!/usr/bin/env python3
"""Build a revision-stamped, self-contained gallery and Sphinx HTML archive."""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "docs/site"
MANUAL = ROOT / "build/manual"
OUT_PARENT = ROOT / "build/public-html"
LAUNCHER = ROOT / "scripts/public_site_launcher.py"
REQUIRED = (
    "index.html", "reference/index.html", "reference/native-feature-history.html",
    "reference/current-capabilities.html", "search.html",
    "api/solidcraft_trivariate/index.html", "_static/mathjax/tex-mml-svg.js",
)


def build_revision():
    revision = subprocess.check_output(
        ["git", "rev-parse", "--verify", "HEAD"], cwd=ROOT, text=True).strip()
    dirty = subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=no"], cwd=ROOT, text=True)
    if dirty:
        raise SystemExit("Refusing a non-reproducible package from a dirty tracked worktree")
    return revision


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    revision = build_revision()
    missing = [name for name in REQUIRED if not (MANUAL / name).is_file()]
    if missing:
        parser.error("build the complete manual with make docs first; missing: " + ", ".join(missing))
    if OUT_PARENT.exists():
        shutil.rmtree(OUT_PARENT)
    OUT_PARENT.mkdir(parents=True)
    out = OUT_PARENT / "SolidCraftTrivariate-Site"
    shutil.copytree(SITE, out)
    for name in ("LICENSE", "THIRD-PARTY-NOTICES.md", "RUST-NOTICES.txt"):
        shutil.copyfile(ROOT / name, out / name)
    shutil.rmtree(out / "manual")
    shutil.copytree(MANUAL, out / "manual")
    entry = out / "index.html"
    content = entry.read_text(encoding="utf-8")
    # The unbuilt site links to the readable sources. Resolve those same
    # links and illustrations to the local Sphinx and Rustdoc outputs.
    content = re.sub(r'href="\.\./rtd/([\w/-]+)\.rst"', r'href="./manual/\1.html"', content)
    content = content.replace('href="../../src/lib.rs"', 'href="./manual/api/solidcraft_trivariate/index.html"')
    content = content.replace('src="../rtd/reference/images/', 'src="./manual/_images/')
    marker = "@@BUILD_SHA@@"
    if content.count(marker) != 2 or f"<!--{marker}-->" not in content:
        raise SystemExit("Project homepage needs a revision marker in metadata and a build comment")
    content = content.replace(f"<!--{marker}-->", f'<p class="hero-note">Source revision <code>{revision}</code></p>')
    entry.write_text(content.replace(marker, revision), encoding="utf-8")
    shutil.copyfile(LAUNCHER, out / "LANCER-LE-SITE.py")
    (out / "BUILD-REVISION.txt").write_text(
        f"Source revision: {revision}\n"
        "Manual: Sphinx HTML built from this checkout\n",
        encoding="utf-8")
    (out / "LIRE-MOI.txt").write_text(
        "SOLIDCRAFT TRIVARIATE — OFFLINE HTML SITE\n\n"
        "This archive contains the project overview, geometry galleries and "
        "the compiled scientific manual.\n\n"
        "Extract the archive, then run: python3 LANCER-LE-SITE.py\n"
        "The launcher serves this directory on a free 127.0.0.1 port and opens "
        "the project overview. Use Ctrl+C to stop it.\n\n"
        "Build revision: " + revision + "\n"
        "Build and validation instructions: docs/site/README.md in the source repository.\n",
        encoding="utf-8")
    (out / "VERIFICATION.txt").write_text(
        "SOLIDCRAFT TRIVARIATE — ARCHIVE BUILD RECEIPT\n\n"
        f"Source revision: {revision}\n"
        "This file is completed by scripts/check_public_docs.py after static, archive and HTTP checks.\n"
        "A successful Sphinx build alone is not the public-site acceptance test.\n",
        encoding="utf-8")
    missing = [name for name in ("index.html", "project.css", "style.css", "hub.css",
                                  "illustrations/construction-tree.svg", "manual/index.html",
                                  "LANCER-LE-SITE.py", "LIRE-MOI.txt", "VERIFICATION.txt")
               if not (out / name).is_file()]
    if missing:
        raise SystemExit("Incomplete site tree: " + ", ".join(missing))
    archive = ROOT / "build" / f"SolidCraftTrivariate-Site-{revision[:12]}.zip"
    archive.parent.mkdir(parents=True, exist_ok=True)
    archive.unlink(missing_ok=True)
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED, compresslevel=8) as z:
        for path in sorted(out.rglob("*")):
            if path.is_file():
                z.write(path, path.relative_to(OUT_PARENT).as_posix())
    print(f"Site tree: {out}")
    print(f"Archive: {archive}")
    print(f"Source revision: {revision}")


if __name__ == "__main__":
    main()
