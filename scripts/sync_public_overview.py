#!/usr/bin/env python3
"""Render public capability summaries from the maintained JSON registry.

This checks documentation consistency only; it does not qualify capabilities.
"""
import argparse
import html
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/site/capabilities.json"
SHA = re.compile(r"^[0-9a-f]{40}$")


def rendered(data):
    columns, rows, evidence = data["columns"], data["rows"], data["evidence"]
    if len(columns) != 6 or len(rows) != len(evidence):
        raise ValueError("capability registry needs six columns and one evidence link per row")
    if any(len(row) != len(columns) for row in rows):
        raise ValueError("capability row has the wrong number of cells")
    if len({row[0] for row in rows}) != len(rows):
        raise ValueError("duplicate capability")
    revision = (f"Implementation snapshot: main `{data['main']}`; "
                f"S4.4 qualified production tree `{data['s44_qualified_tree']}`; "
                f"status dated {data['as_of']}.")
    md_rows = [[f"[{row[0]}]({link})", *row[1:]]
               for row, link in zip(rows, evidence)]
    md = revision + "\n\n" + "\n".join(
        "| " + " | ".join(row) + " |"
        for row in [columns, ["---"] * len(columns), *md_rows])
    rst_rows = [[f"`{row[0]} <{link}>`_", *row[1:]]
                for row, link in zip(rows, evidence)]
    rst = (f"Implementation snapshot: main ``{data['main']}``; S4.4 qualified "
           f"production tree ``{data['s44_qualified_tree']}``; status dated ``{data['as_of']}``.\n\n"
           ".. list-table::\n   :header-rows: 1\n   :widths: 17 12 12 16 18 25\n\n"
           + "\n".join("   * - " + row[0] + "\n" +
                        "\n".join("     - " + cell for cell in row[1:])
                        for row in [columns, *rst_rows]))
    esc = html.escape
    html_rows = [
        f'<tr><th scope="row"><a href="{esc(link)}">{esc(row[0])}</a></th>'
        + "".join(f"<td>{esc(cell)}</td>" for cell in row[1:]) + "</tr>"
        for row, link in zip(rows, evidence)
    ]
    table = (f'<p class="cap-snapshot">Implementation snapshot: main '
             f'<code>{esc(data["main"])}</code>; S4.4 qualified production tree '
             f'<code>{esc(data["s44_qualified_tree"])}</code>; status dated '
             f'{esc(data["as_of"])}.</p><div class="cap-scroll"><table class="cap-table">'
             '<thead><tr>' + "".join(f"<th>{esc(col)}</th>" for col in columns)
             + "</tr></thead><tbody>" + "\n".join(html_rows)
             + "</tbody></table></div>")
    return [
        ("README.md", "<!-- capabilities:start -->", "<!-- capabilities:end -->", md, "\n"),
        ("docs/site/index.html", "<!-- capabilities:start -->", "<!-- capabilities:end -->", table, "\n"),
        ("docs/rtd/reference/current-capabilities.rst", ".. capabilities-start", ".. capabilities-end", rst, "\n\n"),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the marked summary blocks")
    args = parser.parse_args()
    data = json.loads(DATA.read_text(encoding="utf-8"))
    if not SHA.fullmatch(data.get("main", "")):
        raise SystemExit("capability registry main must be a full commit SHA")
    problems = []
    for rel, start, end, content, gap in rendered(data):
        path = ROOT / rel
        text = path.read_text(encoding="utf-8")
        if text.count(start) != 1 or text.count(end) != 1:
            problems.append(f"{rel}: missing or duplicate generated-block markers")
            continue
        before, _, remainder = text.partition(start)
        _, _, after = remainder.partition(end)
        expected = before + start + gap + content + gap + end + after
        if expected != text:
            if args.write:
                path.write_text(expected, encoding="utf-8")
            else:
                problems.append(f"{rel}: stale capability summary")
    if problems:
        raise SystemExit("\n".join(problems))
    print("Public capability summaries match docs/site/capabilities.json (3 files).")


if __name__ == "__main__":
    main()
