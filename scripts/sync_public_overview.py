#!/usr/bin/env python3
"""Check or regenerate the public capability tables from the dated registry.

This is a documentation freshness check, not a qualification of the kernel.
It deliberately does not fetch branches or promote review capabilities.
"""
import argparse
import html
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/site/capabilities.json"

def rendered(data):
    cols = data["columns"]
    rows = data["rows"]
    evidence = data["evidence"]
    if len(rows) != len(evidence) or any(len(row) != len(cols) for row in rows):
        raise ValueError("invalid capability registry shape")
    if len({row[0] for row in rows}) != len(rows):
        raise ValueError("duplicate capability")
    md_rows = [[f"[{row[0]}]({link})", *row[1:]]
               for row, link in zip(rows, evidence)]
    md = "\n".join("| " + " | ".join(row) + " |"
                   for row in [cols, ["---"] * len(cols), *md_rows])
    rst_rows = [[f"`{row[0]} <{link}>`_", *row[1:]]
                for row, link in zip(rows, evidence)]
    rst = "\n".join([
        ".. list-table::", "   :header-rows: 1", "   :widths: 23 19 21 37", "",
        *["   * - " + row[0] + "\n" +
          "\n".join("     - " + cell for cell in row[1:])
          for row in [cols, *rst_rows]],
    ])
    esc = html.escape
    html_rows = [
        f'<tr><th scope="row"><a href="{esc(link)}">{esc(row[0])}</a></th>'
        + "".join(f"<td>{esc(cell)}</td>" for cell in row[1:]) + "</tr>"
        for row, link in zip(rows, evidence)
    ]
    table = ('<table class="cap-table"><thead><tr>'
             + "".join(f"<th>{esc(col)}</th>" for col in cols)
             + "</tr></thead><tbody>" + "\n".join(html_rows) + "</tbody></table>")
    return [
        ("README.md", "<!-- capabilities:start -->", "<!-- capabilities:end -->", md, "\n"),
        ("docs/site/index.html", "<!-- capabilities:start -->", "<!-- capabilities:end -->", table, "\n"),
        ("docs/rtd/reference/current-capabilities.rst", ".. capabilities-start", ".. capabilities-end", rst, "\n\n"),
    ]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate table blocks")
    args = parser.parse_args()
    data = json.loads(DATA.read_text(encoding="utf-8"))
    problems = []
    for rel, start, end, content, gap in rendered(data):
        path = ROOT / rel
        text = path.read_text(encoding="utf-8")
        if text.count(start) != 1 or text.count(end) != 1:
            problems.append(f"{rel}: missing or duplicate table markers")
            continue
        before, _, remainder = text.partition(start)
        _, _, after = remainder.partition(end)
        expected = before + start + gap + content + gap + end + after
        if expected != text:
            if args.write:
                path.write_text(expected, encoding="utf-8")
            else:
                problems.append(f"{rel}: stale table")
        for key in ("main", "s44_review"):
            if data[key][:7] not in expected:
                problems.append(f"{rel}: update displayed {key} revision")
    if problems:
        raise SystemExit("\n".join(problems))
    print("Public capability tables match the dated registry (3 files).")

if __name__ == "__main__":
    main()
