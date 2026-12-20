"""Match every article DOI against the publisher's Crossref deposit and DOI resolver."""

import argparse
import concurrent.futures
import json
from pathlib import Path
import re
import time
import unicodedata
from urllib.error import HTTPError
from urllib.parse import quote
from urllib.request import build_opener, HTTPRedirectHandler, Request

ROOT = Path(__file__).resolve().parents[1]
UA = "SolidCraftTrivariate-article/1.0 (https://github.com/jeffwitz/SolidCraftTrivariate)"


def entries():
    """The local bibliography uses one braced field per line, no BibTeX macros."""
    text = (ROOT / "references.bib").read_text(encoding="utf-8")
    result = {}
    for block in text.split("@")[1:]:
        key = block.split("{", 1)[1].split(",", 1)[0]
        fields = dict(re.findall(r"^  (\w+) = \{(.*)\},?$", block, re.M))
        if key in result or not re.fullmatch(r"10\.\d{4,9}/[^\s{}]+", fields["doi"]):
            raise ValueError(f"Invalid record: {key}")
        result[key] = fields
    if not result or len({v["doi"].lower() for v in result.values()}) != len(result):
        raise ValueError("Missing or duplicated DOI")
    return result


def normalize(s):
    return "".join(
        x for x in unicodedata.normalize("NFKD", s).casefold() if x.isalnum()
    )


class LandingPage(HTTPRedirectHandler):
    """Stop at the DOI resolver: the publisher may require a subscription."""

    def redirect_request(self, *args, **kwargs):
        return None


def read(url, redirect=False):
    opener = build_opener(LandingPage()) if redirect else build_opener()
    for attempt in range(3):
        try:
            with opener.open(Request(url, headers={"User-Agent": UA}), timeout=20) as r:
                if redirect:
                    raise ValueError("No redirect from doi.org")
                return json.load(r)["message"]
        except HTTPError as exc:
            if redirect and exc.code in (301, 302, 303, 307, 308):
                if exc.headers["Location"].startswith(("https://", "http://")):
                    return exc.code
            if exc.code < 500 and exc.code != 429 or attempt == 2:
                raise
        except OSError:
            if attempt == 2:
                raise
        time.sleep(2**attempt)


def verify(item):
    key, b = item
    path = quote(b["doi"], safe="/()")
    try:
        m = read("https://api.crossref.org/works/" + path)
        if m["DOI"].casefold() != b["doi"].casefold():
            raise ValueError("DOI mismatch")
        if normalize(m["title"][0]) != normalize(b["title"]):
            raise ValueError("title mismatch")
        if normalize(m["author"][0]["family"]) != normalize(b["author"].split(",")[0]):
            raise ValueError("first author mismatch")
        year = m.get("published-print", m["published"])["date-parts"][0][0]
        if str(year) != b["year"]:
            raise ValueError("year mismatch")
        code = read("https://doi.org/" + path, redirect=True)
        print(f"{key}: Crossref OK, doi.org {code}", flush=True)
        time.sleep(0.35)
        return True
    except (OSError, KeyError, ValueError) as exc:
        print(f"{key}: {b['doi']} not verified: {exc}", flush=True)
        return False


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--offline", action="store_true", help="check citation coverage only"
    )
    args = parser.parse_args()
    records = entries()
    cites = {
        key.strip()
        for path in ROOT.glob("*.tex")
        for keys in re.findall(r"\\cite\{([^}]+)\}", path.read_text())
        for key in keys.split(",")
    }
    if cites != set(records):
        raise SystemExit(f"Unresolved or unused keys: {cites ^ set(records)}")
    if not args.offline:
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            ok = list(pool.map(verify, records.items()))
        print(f"{sum(ok)}/{len(records)} verified")
        if not all(ok):
            raise SystemExit(1)
    else:
        print(f"{len(cites)} cited keys with distinct DOIs (offline)")
