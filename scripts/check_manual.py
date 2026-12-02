"""Check the built Sphinx manual as a reader navigating a project subdirectory."""
from html.parser import HTMLParser
import json
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1] / "build/manual"


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []
        self.anchors = set()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if attrs.get("id"):
            self.anchors.add(attrs["id"])
        if tag == "a" and attrs.get("name"):
            self.anchors.add(attrs["name"])
        if tag in {"a", "link", "img", "script"}:
            link = attrs.get("href") or attrs.get("src")
            if link:
                self.links.append(link)


def check():
    pages = sorted(p for p in ROOT.rglob("*.html")
                   if p.relative_to(ROOT).parts[0] not in {"api", "_static"})
    if not pages:
        raise ValueError("No built manual found")
    parsed = {}
    for page in pages:
        parser = Links()
        parser.feed(page.read_text(encoding="utf-8"))
        parsed[page] = parser
    targets = set()
    for page, parser in parsed.items():
        for href in parser.links:
            url = urlsplit(href)
            if url.netloc or url.scheme:
                continue
            dest = (page.parent / unquote(url.path)).resolve() if url.path else page
            if not dest.is_relative_to(ROOT) or not dest.exists():
                raise ValueError(f"{page.relative_to(ROOT)} links to missing {href}")
            if url.fragment and dest in parsed:
                if unquote(url.fragment) not in parsed[dest].anchors:
                    raise ValueError(f"{page.relative_to(ROOT)} links to missing anchor {href}")
            targets.add(dest)
    required_entries = [
        "tutorials/index.html", "how-to/index.html",
        "reference/index.html", "explanation/index.html",
        "tutorials/solidcraft-plugin.html", "how-to/solidcraft-fieldcraft.html",
        "reference/fieldcraft-plugin.html", "explanation/plugin-boundaries.html",
        "api/solidcraft_trivariate/index.html", "search.html",
        "_static/kernel-figures/manifest.json",
    ]
    guide_pages = [
        "kernel-philosophy", "persistent-volumes", "exact-interfaces",
        "embedded-edges", "pocket-terminations", "exact-arithmetic",
        "proof-contract", "illustration-workflow",
    ]
    required_entries.extend(f"reference/{name}.html" for name in guide_pages)
    manifest = json.loads((ROOT / "_static/kernel-figures/manifest.json").read_text())
    required_entries.extend(f"_images/{figure['file']}" for figure in manifest["figures"])
    for required in required_entries:
        if ROOT / required not in targets:
            raise ValueError(f"Unreachable manual entry: {required}")
    print(f"Verified {len(pages)} manual pages, {len(targets)} local link targets, "
          f"internal anchors and {len(manifest['figures'])} construction figures.")


if __name__ == "__main__":
    check()
