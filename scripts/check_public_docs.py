#!/usr/bin/env python3
"""Audit the complete offline site, its archive, local links and HTTP routes."""
from __future__ import annotations

import argparse
from collections import Counter
from html.parser import HTMLParser
import hashlib
import json
from pathlib import Path
import re
import shutil
import select
import subprocess
import sys
import tempfile
import time
from urllib.parse import unquote, urlsplit
from urllib.request import urlopen
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from functools import partial
import threading
import zipfile


REQUIRED = (
    "index.html", "project.css", "style.css", "hub.css", "LANCER-LE-SITE.py",
    "LIRE-MOI.txt", "VERIFICATION.txt", "BUILD-REVISION.txt", "illustrations/construction-tree.svg",
    "shapes.html", "compare.html", "edges.html", "booleans.html",
    "manual/index.html", "manual/search.html",
    "manual/reference/native-feature-history.html",
    "manual/reference/current-capabilities.html",
    "manual/api/solidcraft_trivariate/index.html",
    "manual/api/index.html",
    "manual/_static/mathjax/tex-mml-svg.js", "experiments.json",
)
FRAGMENTS_SKIP = ("manual/api/",)
DATA_SUFFIXES = {".json", ".step", ".stp", ".sc", ".wasm", ".svg", ".png", ".webp", ".bin"}
MATHJAX_SHA256 = "32b45577db755becd5a92c088ea5b9011de56ee5011485fee0e90110dab3dfb9"
CSS_URL = re.compile(r"url\(\s*['\"]?([^)'\"]+)")
CSS_IMPORT = re.compile(r"@import\s+(?:url\()?['\"]([^'\"]+)")


class HTMLReferences(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.references: list[str] = []
        self.anchors: set[str] = set()

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if values.get("id"):
            self.anchors.add(values["id"])
        if tag == "a" and values.get("name"):
            self.anchors.add(values["name"])
        for key in ("href", "src", "poster", "data"):
            if values.get(key):
                self.references.append(values[key])
        if values.get("srcset"):
            for candidate in values["srcset"].split(","):
                url = candidate.strip().split()[0] if candidate.strip() else ""
                if url:
                    self.references.append(url)


def parse_html(path: Path) -> HTMLReferences:
    parser = HTMLReferences()
    parser.feed(path.read_text(encoding="utf-8", errors="replace"))
    return parser


def target_for(root: Path, source: Path, reference: str) -> tuple[Path | None, str]:
    url = urlsplit(reference.strip())
    if url.scheme or url.netloc or reference.startswith("//"):
        return None, ""
    decoded = unquote(url.path)
    target = (root / decoded.lstrip("/")) if decoded.startswith("/") else (
        source.parent / decoded if decoded else source)
    target = target.resolve()
    if not target.is_relative_to(root.resolve()):
        raise ValueError(f"reference escapes site root: {source.relative_to(root)} -> {reference}")
    if target.is_dir():
        target = target / "index.html"
    return target, unquote(url.fragment)


def static_audit(root: Path) -> dict:
    root = root.resolve()
    missing: list[str] = []
    html_files = sorted(root.rglob("*.html"))
    parsed = {path: parse_html(path) for path in html_files}
    ref_count = 0
    anchor_count = 0
    rustdoc_fragment_skips = 0
    for source, parser in parsed.items():
        for reference in parser.references:
            target, fragment = target_for(root, source, reference)
            if target is None:
                continue
            ref_count += 1
            if not target.is_file():
                missing.append(f"{source.relative_to(root)} -> {reference}")
                continue
            if fragment and target in parsed:
                if any(source.relative_to(root).as_posix().startswith(p) or
                       target.relative_to(root).as_posix().startswith(p) for p in FRAGMENTS_SKIP):
                    rustdoc_fragment_skips += 1
                    continue
                anchor_count += 1
                if fragment not in parsed[target].anchors:
                    missing.append(f"missing fragment #{fragment}: {source.relative_to(root)} -> {reference}")

    # Check CSS imports and url() resources independently from HTML references.
    for source in root.rglob("*.css"):
        text = source.read_text(encoding="utf-8", errors="replace")
        refs = CSS_URL.findall(text) + CSS_IMPORT.findall(text)
        for reference in refs:
            target, _ = target_for(root, source, reference)
            if target is None:
                continue
            ref_count += 1
            if not target.is_file():
                missing.append(f"{source.relative_to(root)} -> {reference}")

    # Gallery index and audit manifests carry assets fetched dynamically by
    # WebGL views. Only explicit asset-valued fields are interpreted as paths;
    # descriptive commands and prose may contain filename-like text.
    data_targets: set[Path] = set()
    manifest_paths = {root / "experiments.json"}
    manifest_paths.update(root.rglob("manifest.json"))
    manifest_paths.update(root.rglob("*.manifest.json"))
    manifest_paths.update(root.rglob("audit.json"))
    manifest_paths.update(root.rglob("*.audit.json"))
    def manifest_strings(value, key=""):
        if isinstance(value, dict):
            for name, child in value.items():
                yield from manifest_strings(child, str(name).lower())
        elif isinstance(value, list):
            for child in value:
                yield from manifest_strings(child, key)
        elif isinstance(value, str) and (key in {"file", "path"} or
                                         key.endswith(("_path", "_file", "_asset"))):
            yield value

    for source in sorted(manifest_paths):
        if not source.is_file():
            continue
        try:
            payload = json.loads(source.read_text(encoding="utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError):
            continue
        if source.name == "experiments.json":
            candidates = (item[field] for item in payload if isinstance(item, dict)
                          for field in ("audit", "model", "source", "step", "representation")
                          if isinstance(item.get(field), str))
        elif source.name == "manifest.json":
            candidates = manifest_strings(payload)
        else:
            representation = payload.get("exact_patch_representation", {})
            candidates = [representation["path"]] if isinstance(representation, dict) and \
                isinstance(representation.get("path"), str) else []
        for candidate in candidates:
            url = urlsplit(candidate.strip())
            if url.scheme or url.netloc or Path(url.path).suffix.lower() not in DATA_SUFFIXES:
                continue
            if url.path.startswith(("data/", "box-cylinder/")):
                target = (root / unquote(url.path)).resolve()
                if not target.is_relative_to(root):
                    raise ValueError(f"manifest path escapes site root: {candidate}")
            else:
                target, _ = target_for(root, source, candidate)
            if target is not None:
                if not target.is_file():
                    missing.append(f"{source.relative_to(root)} manifest -> {candidate}")
                else:
                    data_targets.add(target)
    if missing:
        raise ValueError("Missing local references (first 30):\n" + "\n".join(missing[:30])
                         + f"\nTotal missing: {len(missing)}")
    absent = [item for item in REQUIRED if not (root / item).is_file()]
    if absent:
        raise ValueError("Missing required package files: " + ", ".join(absent))
    mathjax = root / "manual/_static/mathjax/tex-mml-svg.js"
    if hashlib.sha256(mathjax.read_bytes()).hexdigest() != MATHJAX_SHA256:
        raise ValueError("Bundled MathJax 3.2.1 asset differs from the reviewed checksum")
    home_tree = root / "illustrations/construction-tree.svg"
    manual_tree = root / "manual/_images/construction-tree.svg"
    if not manual_tree.is_file() or home_tree.read_bytes() != manual_tree.read_bytes():
        raise ValueError("Site and feature-history reference must use the same construction-tree SVG")
    revision_lines = (root / "BUILD-REVISION.txt").read_text(encoding="utf-8").splitlines()
    revision = revision_lines[0].removeprefix("Source revision: ") if revision_lines else ""
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError("BUILD-REVISION.txt does not contain a full Git SHA")
    entry = (root / "index.html").read_text(encoding="utf-8")
    for plate in ("c5-native", "round-transport", "c5-pressure-l3"):
        if f'src="./manual/_images/{plate}.png"' not in entry:
            raise ValueError(f"Project home is missing the shared manual plate: {plate}")
    if f'project-home-{revision}' not in entry:
        raise ValueError("project home build marker differs from BUILD-REVISION.txt")
    return {"html_pages": len(html_files), "local_references": ref_count,
            "static_fragments": anchor_count, "rustdoc_fragment_skips": rustdoc_fragment_skips,
            "manifest_assets": len(data_targets), "manifest_asset_bytes": sum(p.stat().st_size for p in data_targets)}


class NoCacheServer(SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Cache-Control", "no-store, max-age=0")
        self.send_header("Pragma", "no-cache")
        super().end_headers()

    def log_message(self, fmt, *args):
        pass


def http_audit(root: Path) -> dict:
    server = ThreadingHTTPServer(("127.0.0.1", 0), partial(NoCacheServer, directory=str(root)))
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    base = f"http://127.0.0.1:{server.server_port}"
    routes = {
        "/": "Native volumetric CAD",
        "/index.html": "project-home-",
        "/manual/": "SolidCraft Trivariate",
        "/manual/reference/native-feature-history.html": "Native feature history",
        "/manual/reference/current-capabilities.html": "Current capabilities",
        "/manual/reference/singular-maps.html": "Singular maps and certified Rust elasticity",
        "/manual/explanation/singular-maps.html": "Appendix: when the polynomial solver permits a boundary zero",
        "/manual/tutorials/compact-pocket.html": "Solve a compact pocket with a fillet",
        "/manual/how-to/diagnose-singular.html": "Diagnose a refused or sensitive native solve",
        "/manual/tutorials/first-volume.html": "One plate, one volume, one load",
        "/manual/tutorials/crossing.html": "Change a fillet without rewiring the solid",
        "/manual/tutorials/shared-study.html": "Solve the shared crossing and check its archive",
        "/manual/how-to/choose-route.html": "Choose a solver from the files you have",
        "/manual/explanation/construction.html": "How two sketches become one curved solid",
        "/manual/explanation/regular-maps.html": "scale-and-shape.svg",
        "/manual/explanation/round-and-reuse.html": "round-transport.png",
        "/manual/explanation/immersion.html": "Where immersion and B-reps fit",
        "/manual/reference/cad-to-iga.html": "c5-extraction.png",
        "/manual/reference/physical-splines.html": "Immersed splines on a physical grid",
        "/manual/explanation/fitted-thb.html": "c5-pressure-l3.png",
        "/manual/reference/shared-volume.html": "Shared volumes, files and field identifiers",
        "/manual/search.html": "Search",
        "/manual/api/solidcraft_trivariate/index.html": "solidcraft_trivariate",
        "/shapes.html": "Shapes",
        "/compare.html": "Compare",
        "/edges.html": "Fillets",
        "/booleans.html": "Boolean operations",
        "/booleans-crossed.html": "Crossed sketch tools",
        "/box-cylinder.html": "Boolean",
        "/illustrations/construction-tree.svg": "<svg",
    }
    total_bytes = 0
    try:
        for path, signature in routes.items():
            with urlopen(base + path, timeout=15) as response:
                body = response.read()
                total_bytes += len(body)
                if response.status != 200 or "no-store" not in response.headers.get("Cache-Control", ""):
                    raise ValueError(f"bad HTTP status/cache policy for {path}")
                if signature.casefold() not in body.decode("utf-8", errors="replace").casefold():
                    raise ValueError(f"HTTP 200 served unexpected content for {path}")
        query = "/shapes.html?model="
        model = next(root.glob("*.model.json"), None)
        if model:
            query += model.name
            with urlopen(base + query, timeout=15) as response:
                body = response.read()
                total_bytes += len(body)
                if response.status != 200:
                    raise ValueError("legacy model query route failed")
        downloads = ["box-cylinder/result.model.json", "box-cylinder/result.step"]
        checked_downloads = []
        for rel in downloads:
            if (root / rel).is_file():
                with urlopen(base + "/" + rel, timeout=15) as response:
                    body = response.read()
                    total_bytes += len(body)
                    if response.status != 200 or not body:
                        raise ValueError(f"download route failed: {rel}")
                    checked_downloads.append(rel)
        return {"http_gets": len(routes) + 1 + len(checked_downloads),
                "http_bytes": total_bytes, "downloads": checked_downloads,
                "base_url": base}
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=3)


def launcher_audit(site: Path, extraction_root: Path) -> dict:
    process = subprocess.Popen(
        [sys.executable, str(site / "LANCER-LE-SITE.py"), "--no-browser"],
        cwd=extraction_root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, bufsize=1)
    lines = []
    base = None
    deadline = time.monotonic() + 10
    try:
        readable, _, _ = select.select([process.stdout], [], [], 10)
        if not readable:
            raise ValueError("site launcher produced no startup output")
        line = process.stdout.readline()
        while line and time.monotonic() < deadline:
            lines.append(line.rstrip())
            match = re.search(r"URL: (http://127\.0\.0\.1:\d+/)", line)
            if match:
                base = match.group(1)
                break
            # The launcher emits its complete startup banner in one flushed
            # write. readline() consumes the remaining lines from TextIO's
            # buffer; select() would not see those already-buffered bytes.
            line = process.stdout.readline()
        if not base:
            raise ValueError("site launcher did not start from a different working directory: "
                             + " | ".join(lines))
        with urlopen(base, timeout=5) as response:
            body = response.read().decode("utf-8", errors="replace")
            if response.status != 200 or "project-home-" not in body:
                raise ValueError("launcher root did not serve the revision-stamped project home")
            if "no-store" not in response.headers.get("Cache-Control", ""):
                raise ValueError("launcher response does not disable cache reuse")
        return {"launcher_url": base, "launcher_cwd": str(extraction_root)}
    finally:
        process.terminate()
        try:
            process.wait(timeout=3)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait(timeout=3)


def archive_audit(archive: Path, expected_site: Path) -> tuple[Path, Path]:
    if not archive.is_file():
        raise ValueError(f"archive missing: {archive}")
    with zipfile.ZipFile(archive) as z:
        corrupt = z.testzip()
        if corrupt:
            raise ValueError(f"corrupt ZIP member: {corrupt}")
        names = z.namelist()
        if any(not name.startswith("SolidCraftTrivariate-Site/") for name in names):
            raise ValueError("archive contains a path outside the single site root")
        prefixes = {name.split("/", 1)[0] for name in names if "/" in name}
        if prefixes != {"SolidCraftTrivariate-Site"}:
            raise ValueError(f"archive must contain one site root, found: {sorted(prefixes)}")
        if any(Path(name).is_absolute() or ".." in Path(name).parts for name in names):
            raise ValueError("archive contains an unsafe path")
    temp = Path(tempfile.mkdtemp(prefix="sct-docs-zip-audit-"))
    with zipfile.ZipFile(archive) as z:
        z.extractall(temp)
    extracted = temp / "SolidCraftTrivariate-Site"
    expected_files = {p.relative_to(expected_site).as_posix() for p in expected_site.rglob("*") if p.is_file()}
    extracted_files = {p.relative_to(extracted).as_posix() for p in extracted.rglob("*") if p.is_file()}
    if extracted_files != expected_files:
        missing = sorted(expected_files - extracted_files)
        extra = sorted(extracted_files - expected_files)
        raise ValueError(f"ZIP file set differs from packaged tree; missing={missing[:10]}, extra={extra[:10]}")
    for source in expected_site.rglob("*"):
        if source.is_file():
            rel = source.relative_to(expected_site)
            other = extracted / rel
            if not other.is_file() or source.read_bytes() != other.read_bytes():
                raise ValueError(f"ZIP extraction differs from packaged tree: {rel}")
    return temp, extracted


def repack(site: Path, archive: Path):
    temp = archive.with_suffix(".zip.tmp")
    temp.unlink(missing_ok=True)
    with zipfile.ZipFile(temp, "w", zipfile.ZIP_DEFLATED, compresslevel=8) as z:
        for path in sorted(site.rglob("*")):
            if path.is_file():
                z.write(path, Path("SolidCraftTrivariate-Site") / path.relative_to(site))
    temp.replace(archive)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, required=True, help="packaged site directory")
    parser.add_argument("--archive", type=Path, help="single-root ZIP archive (derived from revision if omitted)")
    parser.add_argument("--write-receipt", action="store_true", help="write measured T1-T4 results into the site and ZIP")
    args = parser.parse_args()
    site = args.site.resolve()
    if args.archive:
        archive = args.archive.resolve()
    else:
        revision_line = (site / "BUILD-REVISION.txt").read_text(encoding="utf-8").splitlines()[0]
        revision = revision_line.removeprefix("Source revision: ")
        archive = site.parents[1] / f"SolidCraftTrivariate-Site-{revision[:12]}.zip"
    extracted_root, extracted = archive_audit(archive, site)
    try:
        # Audit what a recipient actually extracts. archive_audit already
        # proves that its complete file set and bytes match the build tree.
        static = static_audit(extracted)
        http = http_audit(extracted)
        launcher = launcher_audit(extracted, extracted_root)
        revision_line = (site / "BUILD-REVISION.txt").read_text(encoding="utf-8").splitlines()[0]
        receipt = (
            "SOLIDCRAFT TRIVARIATE — VERIFIED OFFLINE HTML ARCHIVE\n\n"
            f"{revision_line}\n"
            f"PASS T1 — ZIP CRC and safe one-directory extraction; {sum(1 for _ in extracted.rglob('*') if _.is_file())} files.\n"
            f"PASS T2 — {static['html_pages']} HTML pages; {static['local_references']} local HTML/CSS references; "
            f"{static['static_fragments']} static fragments checked; {static['rustdoc_fragment_skips']} Rustdoc dynamic fragments excluded.\n"
            f"PASS T3 — {static['manifest_assets']} distinct manifest-referenced assets; {static['manifest_asset_bytes']} bytes; package files match extracted ZIP.\n"
            f"PASS T4 — {http['http_gets']} local HTTP GETs returned expected content and no-cache headers; {http['http_bytes']} bytes.\n"
            f"PASS T4 launcher — started from a different working directory at {launcher['launcher_url']}.\n"
            f"Downloads checked: {', '.join(http['downloads']) or 'none found'}.\n"
            "T5 — Browser rendering is reported separately; HTTP checks do not claim visual acceptance.\n"
            "External web links and dynamic WebGL rendering are not part of this static/HTTP audit.\n"
        )
        if args.write_receipt:
            (site / "VERIFICATION.txt").write_text(receipt, encoding="utf-8")
            repack(site, archive)
            with zipfile.ZipFile(archive) as z:
                corrupt = z.testzip()
                if corrupt:
                    raise ValueError(f"receipt repack corrupted: {corrupt}")
            verify_temp, verify_tree = archive_audit(archive, site)
            shutil.rmtree(verify_temp)
        print(receipt, end="")
        print(f"Static audit summary: {json.dumps(static, sort_keys=True)}")
        print(f"HTTP audit summary: {json.dumps({k:v for k,v in http.items() if k != 'base_url'}, sort_keys=True)}")
        print(f"Archive SHA-256: {__import__('hashlib').sha256(archive.read_bytes()).hexdigest()}")
    finally:
        shutil.rmtree(extracted_root, ignore_errors=True)


if __name__ == "__main__":
    main()
