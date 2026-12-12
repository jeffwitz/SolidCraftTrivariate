"""Generate the Sphinx catalogue from the local Rust executable and its fixtures."""
import argparse
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "target/debug/solidcraft-trivariate"
SOURCES = ROOT / "docs/rtd"
GENERATED = SOURCES / "_generated"


def write_examples(families, replay):
    catalog = json.loads((SOURCES / "recipe-examples.json").read_bytes())
    if set(catalog) != set(families):
        raise ValueError("Every native build family must have one downloadable recipe")
    output = GENERATED / "recipes"
    output.mkdir(parents=True, exist_ok=True)
    example_fields = {}
    with tempfile.TemporaryDirectory() as temporary:
        model = Path(temporary) / "model.json"
        for family, entry in catalog.items():
            if "example" in entry:
                recipe = entry["example"]
            else:
                recipe = json.loads((ROOT / entry["path"]).read_bytes())
                for key in entry["pointer"]:
                    recipe = recipe[key]
            if recipe["family"] != family:
                raise ValueError(f"Fixture no longer describes {family}")
            example_fields[family] = sorted(recipe.keys() - {"family"})
            path = output / f"{family}.json"
            path.write_text(json.dumps(recipe, ensure_ascii=False, indent=2) + "\n")
            if replay:
                subprocess.run([CLI, "build", path, model], stdout=subprocess.DEVNULL, check=True)
                audit = json.loads(subprocess.check_output([CLI, "audit", model]))
                if audit.get("status") != "valid":
                    raise ValueError(f"Example audit failed: {family}")

    return example_fields


def catalogue(replay):
    capabilities = json.loads(subprocess.check_output([CLI, "capabilities"]))
    message = subprocess.check_output([CLI, "--help"], text=True).strip()
    commands = message.removeprefix("usage: solidcraft-trivariate ").split(" | ")
    synopses = {command.split()[0]: command for command in commands}
    if set(synopses) != set(capabilities["commands"]):
        raise ValueError("Native help and capabilities disagree on the command inventory")
    purposes = json.loads((SOURCES / "reference/command-purposes.json").read_bytes())
    if purposes.keys() != synopses.keys():
        raise ValueError("Each command needs a reference entry: "
                         + str(purposes.keys() ^ synopses.keys()))
    lines = ["Command reference", "-----------------", ""]
    for name in sorted(synopses):
        lines.extend([f"``{synopses[name]}``", f"   {purposes[name]}", ""])
    lines += ["", "Recipe families", "---------------", "",
              "Download a recipe and pass it directly to ``build RECIPE MODEL``. "
              "Run ``audit MODEL`` to verify the resulting control nets and incidence. "
              "The inputs listed below are the top-level members supplied by that example. "
              "A built-in fixture can be constructed using only its family name.", "",
              ".. list-table::", "   :header-rows: 1", "", "   * - Family", "     - Example inputs", "     - Download"]
    fields = write_examples(capabilities["families"], replay)
    for family in sorted(capabilities["families"]):
        ref = f":download:`Recipe JSON <../_generated/recipes/{family}.json>`"
        inputs = ", ".join(f"``{key}``" for key in fields[family]) or "Built-in fixture"
        lines.extend([f"   * - ``{family}``", f"     - {inputs}", f"     - {ref}"])
    (GENERATED / "catalog.inc").write_text("\n".join(lines) + "\n")
    print(f"Catalogue: {len(synopses)} commands and {len(capabilities['families'])} families.")


def add_api_project_navigation(api_root):
    """Add project return links to generated Rustdoc without hand-editing output."""
    # `cargo doc --lib` has no crate-list landing page, but its shared help and
    # settings pages link to ./index.html. Provide a maintained local entry.
    landing = SOURCES / "templates/api-index.html"
    (api_root / "index.html").write_text(landing.read_text(encoding="utf-8"), encoding="utf-8")

    # Rustdoc 1.99 emits one implementor-loader reference for a public
    # re-exported trait even when the only implementation is on a private
    # helper type. In that case it omits the corresponding empty registry JS.
    # Reuse an empty registry emitted by this exact Rustdoc build so the page
    # remains valid and the Implementors list stays correctly empty.
    import re
    empty_registry = next((p for p in (api_root / "trait.impl").rglob("*.js")
                           if 'Object.fromEntries([["solidcraft_trivariate",[]]])' in
                           p.read_text(encoding="utf-8")), None)
    if empty_registry is None:
        raise ValueError("Rustdoc output has no empty implementor registry template")
    empty_text = empty_registry.read_text(encoding="utf-8")
    repaired = set()
    for page in sorted(api_root.rglob("*.html")):
        text = page.read_text(encoding="utf-8")
        for src in re.findall(r'<script\b[^>]*\bsrc=["\']([^"\']+)["\']', text):
            if "trait.impl/" not in src:
                continue
            path = (page.parent / src.split("?", 1)[0].split("#", 1)[0]).resolve()
            if not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(empty_text, encoding="utf-8")
                repaired.add(path)
    if repaired:
        print(f"Recreated {len(repaired)} empty Rustdoc implementor registry resource(s).")

    for page in sorted(api_root.rglob("*.html")):
        text = page.read_text(encoding="utf-8")
        if "sct-project-navigation" in text:
            continue
        relative_parent = page.relative_to(api_root).parent.parts
        root = "../" * (2 + len(relative_parent))
        manual_root = "../" * (1 + len(relative_parent))
        css = manual_root + "_static/project-navigation.css"
        nav = (
            '<nav class="sct-project-navigation" aria-label="Project documentation navigation">'
            f'<a class="sct-project-home" href="{root}index.html">Project home</a>'
            f'<a href="{root}index.html#history">Construction tree</a>'
            f'<a href="{root}shapes.html">Geometry gallery</a>'
            f'<a href="{manual_root}reference/current-capabilities.html">Current capabilities</a>'
            f'<a href="{manual_root}index.html">Manual home</a></nav>'
        )
        head = re.search(r"</head\s*>", text, flags=re.IGNORECASE)
        body = re.search(r"<body\b[^>]*>", text, flags=re.IGNORECASE)
        if not head or not body:
            raise ValueError(f"Rustdoc page has no standard head/body: {page}")
        link = f'<link rel="stylesheet" href="{css}">\n'
        text = text[:head.start()] + link + text[head.start():]
        body = re.search(r"<body\b[^>]*>", text, flags=re.IGNORECASE)
        body = re.search(r"<main\b[^>]*>", text, flags=re.IGNORECASE) or body
        text = text[:body.end()] + "\n" + nav + "\n" + text[body.end():]
        page.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="build and audit every downloadable recipe")
    catalogue(parser.parse_args().replay)
    api = ROOT / "build/docs-extra/api"
    if api.exists():
        shutil.rmtree(api)
    shutil.copytree(ROOT / "build/docs-cargo/doc", api)
    add_api_project_navigation(api)
