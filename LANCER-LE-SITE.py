#!/usr/bin/env python3
"""Serve the complete packaged site on a free loopback port."""
import argparse
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from html.parser import HTMLParser
from pathlib import Path
import re
import webbrowser

SITE = Path(__file__).resolve().parent
REQUIRED = (
    "index.html", "project.css", "style.css", "hub.css",
    "illustrations/construction-tree.svg", "manual/index.html",
    "manual/reference/native-feature-history.html",
    "manual/api/solidcraft_trivariate/index.html", "experiments.json",
)
ENTRY_MARKER = re.compile(r"^project-home-([0-9a-f]{40})$")


class EntryMetadata(HTMLParser):
    def __init__(self):
        super().__init__()
        self.revision = None

    def handle_starttag(self, tag, attrs):
        attributes = dict(attrs)
        value = attributes.get("content", "")
        if tag == "meta" and attributes.get("name") == "sct-site-entry":
            match = ENTRY_MARKER.fullmatch(value)
            if match:
                self.revision = match.group(1)


class NoCacheHandler(SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Cache-Control", "no-store, max-age=0")
        self.send_header("Pragma", "no-cache")
        super().end_headers()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-browser", action="store_true", help="print the URL without opening a browser")
    args = parser.parse_args()
    missing = [item for item in REQUIRED if not (SITE / item).is_file()]
    if missing:
        parser.error("The site archive is incomplete: " + ", ".join(missing))
    entry = (SITE / "index.html").read_text(encoding="utf-8")
    metadata = EntryMetadata()
    metadata.feed(entry)
    receipt = (SITE / "BUILD-REVISION.txt").read_text(encoding="utf-8") if (SITE / "BUILD-REVISION.txt").is_file() else ""
    if not metadata.revision or metadata.revision not in receipt:
        parser.error("The project homepage build marker does not match BUILD-REVISION.txt")
    handler = partial(NoCacheHandler, directory=str(SITE))
    with ThreadingHTTPServer(("127.0.0.1", 0), handler) as server:
        url = f"http://127.0.0.1:{server.server_port}/"
        print(f"SolidCraft Trivariate HTML site\nDirectory: {SITE}\nURL: {url}\nStop: Ctrl+C", flush=True)
        if not args.no_browser:
            try:
                webbrowser.open(url, new=2)
            except Exception as error:  # browser launch is optional
                print(f"Could not open a browser automatically: {error}", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            print("\nSite server stopped.")


if __name__ == "__main__":
    main()
