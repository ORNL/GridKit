import sys
from pathlib import Path

project = "GridKit"
author = "GridKit Developers"

docs_dir = Path(__file__).parent.resolve()

sys.path.insert(0, str(docs_dir / "_ext"))
extensions = ["breathe", "myst_parser", "sphinx_design", "gridkit_api"]

breathe_projects = {"GridKit": str(docs_dir / "xml")}
breathe_default_project = "GridKit"

primary_domain = "cpp"
cpp_maximum_signature_line_length = 84

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]
html_css_files = ["css/gridkit.css"]
html_js_files = ["filter.js"]
html_theme_options = {
    "collapse_navigation": True,
    "includehidden": True,
    "navigation_depth": 2,
    "titles_only": True,
}

myst_enable_extensions = [
    "alert",
    "amsmath",
    "colon_fence",
    "dollarmath",
    "html_image",
]
myst_fence_as_directive = ["math"]
myst_heading_anchors = 5


exclude_patterns = [
    "_build",
    "README.md",
]
