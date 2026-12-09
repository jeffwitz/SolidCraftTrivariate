#!/usr/bin/env python3
"""Verify the pinned offline MathJax bundle and its license are intact."""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ASSET = ROOT / "docs/rtd/_static/mathjax/tex-mml-svg.js"
LICENSE = ROOT / "docs/rtd/_static/mathjax/LICENSE"
EXPECTED = "32b45577db755becd5a92c088ea5b9011de56ee5011485fee0e90110dab3dfb9"


def main():
    actual = hashlib.sha256(ASSET.read_bytes()).hexdigest()
    if actual != EXPECTED:
        raise SystemExit(f"MathJax 3.2.1 checksum mismatch: {actual}")
    if "Apache License" not in LICENSE.read_text(encoding="utf-8"):
        raise SystemExit("MathJax Apache-2.0 license file is missing or unexpected")
    print(f"Verified local MathJax 3.2.1 SVG bundle and Apache-2.0 license ({actual}).")


if __name__ == "__main__":
    main()
