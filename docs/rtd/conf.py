"""HTML manual for the native kernel and its scientific qualification."""
from pathlib import Path
import os
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))

project = "SolidCraft Trivariate"
author = "SolidCraft Trivariate contributors"
root_doc = "index"
language = "en"
extensions = ["sphinx_rtd_theme", "sphinx.ext.mathjax", "static_math"]
html_theme = "sphinx_rtd_theme"
html_title = "SolidCraft Trivariate"
html_theme_options = {"navigation_depth": 4, "titles_only": False}
html_static_path = ["_static"]
html_css_files = ["kernel-guide.css"]
html_js_files = ["atlas.js"]
html_math_renderer = "static_svg"
exclude_patterns = ["requirements.txt", "_generated/**"]
html_extra_path = [str(Path(__file__).resolve().parents[2] / "build/docs-extra")]
html_baseurl = os.environ.get("READTHEDOCS_CANONICAL_URL", "")
nitpicky = True
