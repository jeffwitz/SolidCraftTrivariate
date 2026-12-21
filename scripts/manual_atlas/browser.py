"""Optional offline manual rendering check. Requires Playwright and a Chromium browser."""

from pathlib import Path
import argparse
from playwright.sync_api import sync_playwright


def inspect(page, path, width):
    page.goto(path.as_uri(), wait_until="load")
    page.evaluate(
        """async()=>{if(window.MathJax?.startup?.promise)await MathJax.startup.promise;await document.fonts.ready}"""
    )
    issues = page.evaluate("""()=>[
        document.documentElement.scrollWidth > innerWidth,
        Array.from(document.images).filter(i=>!i.naturalWidth).length,
        document.querySelectorAll('[data-mjx-error]').length,
        Array.from(document.querySelectorAll('figure')).filter(f=>!f.clientWidth || !f.querySelector('.atlas-expand')).length
        ]""")
    if any(issues):
        raise ValueError(
            f"{path} at {width}: overflow, broken images, math errors, invalid figures = {issues}"
        )
    if path.name in {"regular-maps.html", "singular-maps.html"}:
        page.locator(".atlas-expand").first.click()
        page.locator("dialog img").evaluate("img=>img.decode()")
        page.get_by_text("Zoom +", exact=True).click()
        if not page.locator("dialog .zoomed").count():
            raise ValueError("Zoom unavailable")
        page.keyboard.press("Escape")
        page.locator("dialog").wait_for(state="hidden")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser", help="Optional Chromium executable")
    parser.add_argument("--manual", type=Path, default=Path("build/manual"))
    args = parser.parse_args()
    root = args.manual.resolve()
    paths = sorted(root.glob("*.html"))
    for folder in ("reference", "explanation", "tutorials", "how-to"):
        paths.extend(sorted((root / folder).glob("*.html")))
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=args.browser)
        page = browser.new_page(offline=True)
        for width in [1280, 1067, 390]:
            page.set_viewport_size(dict(width=width, height=820))
            for path in paths:
                inspect(page, path, width)
                if path.name == "index.html" and path.parent in (
                    root,
                    root / "reference",
                ):
                    page.screenshot(path=f"build/{width}-{path.parent.name}-index.png")
            print(f"{width}px: {len(paths)} pages passed", flush=True)
        browser.close()


if __name__ == "__main__":
    main()
