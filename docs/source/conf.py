"""Sphinx configuration for the CAPSIM documentation site.

https://www.sphinx-doc.org/en/master/usage/configuration.html
"""

import os
import re
from datetime import datetime

# -- Project information -----------------------------------------------------

project = "CAPSIM"
author = "Basak Eraslan"
copyright = f"{datetime.now():%Y}, {author}"

# The version from the package source, without importing it (the docs need no install).
_init = os.path.join(os.path.dirname(__file__), "..", "..", "src", "capsim", "__init__.py")
with open(_init) as f:
    release = re.search(r'__version__ = "([^"]+)"', f.read()).group(1)
version = release

# -- General configuration ---------------------------------------------------

extensions = [
    "myst_parser",
    "sphinx_copybutton",
]

exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]
source_suffix = {".md": "markdown"}

# -- MyST --------------------------------------------------------------------

myst_enable_extensions = [
    "colon_fence",
    "deflist",
    "dollarmath",
    "amsmath",
]
myst_heading_anchors = 3

# -- HTML output -------------------------------------------------------------

html_theme = "pydata_sphinx_theme"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_title = f"{project} {version}"
html_show_sourcelink = False

html_theme_options = {
    "github_url": "https://github.com/EraslanBas/CAPSIM",
    "navbar_end": ["theme-switcher", "navbar-icon-links"],
    "navbar_align": "left",
    "show_toc_level": 2,
    "show_nav_level": 1,
    "header_links_before_dropdown": 6,
    "use_edit_page_button": True,
    "show_prev_next": True,
    "secondary_sidebar_items": ["page-toc", "edit-this-page"],
    "footer_start": ["copyright"],
    "footer_end": ["sphinx-version"],
}

html_context = {
    "github_user": "EraslanBas",
    "github_repo": "CAPSIM",
    "github_version": "main",
    "doc_path": "docs/source",
    "default_mode": "auto",
}
