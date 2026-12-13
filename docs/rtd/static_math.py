"""Bake the pinned local MathJax output into Sphinx pages, including offline copies."""
import gzip
import json
import os
from pathlib import Path
import re
from html import unescape

from sphinx.errors import ExtensionError
from sphinx.ext.mathjax import html_visit_displaymath, html_visit_math

ROOT = Path(__file__).parent
CACHE = ROOT / "equations.json.gz"
FORMULA = re.compile(r'(<(span|div) class="math notranslate nohighlight"[^>]*>)(.*?)(</\2>)', re.S)


def render(formulas):
    from playwright.sync_api import sync_playwright

    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel=os.getenv("MATH_BROWSER", "chrome"))
        page = browser.new_page()
        page.evaluate("window.MathJax={startup:{typeset:false},svg:{fontCache:'none'}}")
        page.add_script_tag(path=ROOT / "_static/mathjax/tex-mml-svg.js")
        page.evaluate("()=>MathJax.startup.promise.then(()=>true)")
        return page.evaluate("""keys => Object.fromEntries(keys.map(key => {
            const options = {display: key.startsWith('D')};
            const node = MathJax.tex2svg(key.slice(1), options);
            if (!node.querySelector('svg') || node.querySelector('[data-mml-node=merror],mjx-merror'))
                throw Error('Invalid equation: ' + key);
            node.removeAttribute("tabindex");
            node.removeAttribute("ctxtmenu_counter");
            node.setAttribute("class", "MathJax");
            return [key, node.outerHTML];
        }))""", sorted(formulas))


def setup(app):
    refresh = os.environ.get("UPDATE_MATH") == "1"
    equations = {} if refresh else json.loads(gzip.decompress(CACHE.read_bytes()))
    pending = {}

    def prepare(app, name, template, context, tree):
        def replace(match):
            start, tag, body, end = match.groups()
            display = tag == "div"
            left, right = (r"\[", r"\]") if display else (r"\(", r"\)")
            before, sep, rest = body.partition(left)
            source, close, after = rest.rpartition(right)
            if not sep or not close:
                raise ExtensionError(f"Unexpected math delimiters in {name}")
            key = ("D" if display else "I") + unescape(source)
            if refresh:
                pending[key] = None
                return match[0]
            if key not in equations:
                raise ExtensionError(f"New equation in {name}. Run make docs-equations then rebuild.")
            return start + before + equations[key] + after + end

        if "body" in context:
            context["body"] = FORMULA.sub(replace, context["body"])

    def finish(app, error):
        if refresh and not error and pending:
            data = json.dumps(render(pending), sort_keys=True).encode()
            CACHE.write_bytes(gzip.compress(data, mtime=0))

    app.add_html_math_renderer("static_svg", (html_visit_math, None), (html_visit_displaymath, None))
    app.connect("html-page-context", prepare)
    app.connect("build-finished", finish)
