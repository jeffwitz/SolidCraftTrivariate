"""Check the built Sphinx manual as a reader navigating a project subdirectory."""
from html.parser import HTMLParser
import json
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1] / "build/manual"
SITE = ROOT.parents[1] / "docs/site"


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []
        self.next_page = None
        self.illustrations = []
        self.anchors = set()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "a" and attrs.get("rel") == "next":
            self.next_page = attrs["href"]
        if tag == "img" and attrs.get("alt") and attrs.get("src"):
            self.illustrations.append(attrs["src"])
        if attrs.get("id"):
            self.anchors.add(attrs["id"])
        if tag == "a" and attrs.get("name"):
            self.anchors.add(attrs["name"])
        if tag in {"a", "link", "img", "script"}:
            link = attrs.get("href") or attrs.get("src")
            if link:
                self.links.append(link)


def check_inventory(pages):
    """Keep the published chapter inventory in sync with the current source tree."""
    source = SITE.parent / "rtd"
    expected = {p.relative_to(source).with_suffix("").as_posix() for p in source.rglob("*.rst")}
    rendered = {p.relative_to(ROOT).with_suffix("").as_posix() for p in pages}
    copies = ROOT / "_sources"
    copied = {p.relative_to(copies).as_posix().removesuffix(".rst.txt")
              for p in copies.rglob("*.rst.txt")}
    index = (ROOT / "searchindex.js").read_text(encoding="utf-8").strip()
    search = json.loads(index.removeprefix("Search.setIndex(").removesuffix(")"))
    for key, actual in (("HTML", rendered - {"search", "genindex"}),
                        ("source copies", copied), ("search", set(search["docnames"]))):
        if actual != expected:
            raise ValueError(f"Manual {key} out of sync: {sorted(actual ^ expected)}")


def check():
    pages = sorted(p for p in ROOT.rglob("*.html")
                   if p.relative_to(ROOT).parts[0] not in {"api", "_static"})
    if not pages:
        raise ValueError("No built manual found")
    check_inventory(pages)
    parsed = {}
    for page in pages:
        parser = Links()
        source = page.read_text(encoding="utf-8")
        formulas = source.count('class="math notranslate nohighlight"')
        if formulas and (
            source.count("<mjx-container ") != formulas
            or source.count("<mjx-assistive-mml") != formulas
            or source.count("<svg ") < formulas
            or 'data-mml-node="merror"' in source
        ):
            raise ValueError(f"Incomplete static math rendering: {page.relative_to(ROOT)}")
        if "sct-project-navigation" not in source:
            raise ValueError(f"Missing project return navigation: {page.relative_to(ROOT)}")
        parser.feed(source)
        parsed[page] = parser
    api_pages = sorted((ROOT / "api").rglob("*.html"))
    if not api_pages:
        raise ValueError("Generated Rust API is missing")
    for page in api_pages:
        if "sct-project-navigation" not in page.read_text(encoding="utf-8"):
            raise ValueError(f"Missing project return navigation: {page.relative_to(ROOT)}")
    targets = set()
    for page, parser in parsed.items():
        for href in parser.links:
            url = urlsplit(href)
            if url.netloc or url.scheme:
                continue
            dest = (page.parent / unquote(url.path)).resolve() if url.path else page
            if not dest.is_relative_to(ROOT):
                try:
                    site_target = SITE / dest.relative_to(ROOT.parent)
                except ValueError:
                    site_target = SITE / "__outside_manual__"
                if not site_target.exists():
                    raise ValueError(f"{page.relative_to(ROOT)} links outside the package to missing {href}")
                dest = site_target
            if not dest.exists():
                raise ValueError(f"{page.relative_to(ROOT)} links to missing {href}")
            if url.fragment and dest.suffix == ".html":
                target_parser = parsed.get(dest)
                if target_parser is None and dest.is_relative_to(SITE):
                    target_parser = Links()
                    target_parser.feed(dest.read_text(encoding="utf-8"))
                if target_parser is not None and unquote(url.fragment) not in target_parser.anchors:
                    raise ValueError(f"{page.relative_to(ROOT)} links to missing anchor {href}")
            if url.fragment and dest in parsed:
                if unquote(url.fragment) not in parsed[dest].anchors:
                    raise ValueError(f"{page.relative_to(ROOT)} links to missing anchor {href}")
            targets.add(dest)
    # Check what a reader gets by clicking Next, not only the inventory.
    route = ("index", "construction", "regular-maps", "round-and-reuse", "fitted-thb")
    for here, following in zip(route, route[1:]):
        page = ROOT / "explanation" / f"{here}.html"
        if parsed[page].next_page != f"{following}.html":
            raise ValueError(f"Expected {following} after {here} in the shared reading path")
    required_entries = [
        "tutorials/index.html", "how-to/index.html",
        "tutorials/pocket-study.html", "tutorials/strip.html",
        "tutorials/first-volume.html", "tutorials/crossing.html", "tutorials/shared-study.html",
        "how-to/choose-route.html", "reference/shared-volume.html",
        "explanation/construction.html", "explanation/regular-maps.html",
        "explanation/round-and-reuse.html",
        "explanation/fitted-thb.html", "explanation/immersion.html",
        "reference/index.html", "explanation/index.html",
        "tutorials/compact-pocket.html", "how-to/diagnose-singular.html",
        "reference/cad-to-iga.html", "reference/physical-splines.html",
        "reference/singular-maps.html", "explanation/singular-maps.html",
        "tutorials/solidcraft-plugin.html", "how-to/solidcraft-fieldcraft.html",
        "reference/fieldcraft-plugin.html", "explanation/plugin-boundaries.html",
        "api/solidcraft_trivariate/index.html", "search.html",
        "_static/kernel-figures/manifest.json",
    ]
    for page in (SITE.parent / "rtd/reference").glob("*.rst"):
        html = (ROOT / "reference" / (page.stem + ".html")).read_text()
        if "<figure" not in html:
            raise ValueError(f"{page.name} has no rendered reference illustration")
    guide_pages = [
        "kernel-philosophy", "persistent-volumes", "exact-interfaces",
        "embedded-edges", "pocket-terminations", "exact-arithmetic",
        "proof-contract", "illustration-workflow",
    ]
    required_entries.extend(f"reference/{name}.html" for name in guide_pages)
    manifest = json.loads((ROOT / "_static/kernel-figures/manifest.json").read_text())
    required_entries.extend(f"_images/{figure['file']}" for figure in manifest["figures"])
    # The construction sequence must be illustrated on the right pages,
    # not just copied somewhere in the offline package.
    plates = {
        "explanation/construction": ("c5-native", "c5-sketch", "c5-turns", "c5-edges", "c5-extraction"),
        "explanation/regular-maps": ("scale-and-shape", "c5-turns"),
        "explanation/round-and-reuse": ("round-transport",),
        "explanation/fitted-thb": ("c5-pressure-l0", "c5-pressure-l3"),
        "tutorials/first-volume": ("through-plate",),
        "tutorials/crossing": ("c5-native", "round-transport"),
        "tutorials/shared-study": ("c5-pressure-l0",),
        "reference/current-capabilities": ("c5-extraction",),
        "reference/cad-to-iga": ("c5-extraction", "scale-and-shape", "c5-pressure-l0"),
    }
    for name, sequence in plates.items():
        page = ROOT / f"{name}.html"
        images = [Path(urlsplit(src).path).stem for src in parsed[page].illustrations]
        selected = [stem for stem in images if stem.startswith("c5-")
                    or stem in {"round-transport", "through-plate", "scale-and-shape"}]
        if selected != list(sequence):
            raise ValueError(f"Missing or out-of-order construction plates: {name}")
    # Sphinx also copies unreferenced files from _static. Check them against
    # the illustrated sources, not just against the list of links on disk.
    illustrations = {Path(urlsplit(src).path).name for page in parsed.values()
                     for src in page.illustrations}
    for asset in (ROOT / "_static/atlas").iterdir():
        if asset.suffix in {".svg", ".png"} and asset.name not in illustrations:
            raise ValueError(f"Unused manual plate: {asset.name}")
    for required in required_entries:
        if ROOT / required not in targets:
            raise ValueError(f"Unreachable manual entry: {required}")
    print(f"Verified {len(pages)} Sphinx pages and {len(api_pages)} Rustdoc pages, "
          f"{len(targets)} local Sphinx link targets, internal anchors and "
          f"{len(manifest['figures'])} construction figures and {sum(map(len, plates.values()))} shared-volume plates.")


if __name__ == "__main__":
    check()
