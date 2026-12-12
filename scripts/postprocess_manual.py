#!/usr/bin/env python3
"""Add reproducible project navigation to all generated manual HTML pages."""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
MANUAL = ROOT / "build/manual"


def navigation(relative_page: Path) -> tuple[str, str]:
    depth = 1 + len(relative_page.parent.parts)
    project_root = "../" * depth
    manual_root = "../" * (depth - 1)
    css = f"{manual_root}_static/project-navigation.css"
    nav = (
        '<nav class="sct-project-navigation" aria-label="Project documentation navigation">'
        f'<a class="sct-project-home" href="{project_root}index.html">Project home</a>'
        f'<a href="{project_root}index.html#history">Construction tree</a>'
        f'<a href="{project_root}shapes.html">Geometry gallery</a>'
        f'<a href="{manual_root}reference/current-capabilities.html">Current capabilities</a>'
        f'<a href="{manual_root}index.html">Manual home</a></nav>'
    )
    return f'<link rel="stylesheet" href="{css}">', nav


def process_page(page: Path):
    text = page.read_text(encoding="utf-8")
    if "sct-project-navigation" in text:
        return False
    relative = page.relative_to(MANUAL)
    css, nav = navigation(relative)
    head = re.search(r"</head\s*>", text, flags=re.IGNORECASE)
    body = re.search(r"<body\b[^>]*>", text, flags=re.IGNORECASE)
    if not head or not body:
        raise ValueError(f"Generated page lacks standard head/body: {relative}")
    text = text[:head.start()] + css + "\n" + text[head.start():]
    body = re.search(r"<body\b[^>]*>", text, flags=re.IGNORECASE)
    text = text[:body.end()] + "\n" + nav + "\n" + text[body.end():]
    page.write_text(text, encoding="utf-8")
    return True


def main():
    pages = sorted(MANUAL.rglob("*.html"))
    if not pages:
        raise SystemExit("No generated manual HTML found; run Sphinx first")
    changed = sum(process_page(page) for page in pages)
    print(f"Added project return navigation to {changed} generated manual pages ({len(pages)} total).")


if __name__ == "__main__":
    main()
