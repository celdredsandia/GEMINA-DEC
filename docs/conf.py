"""Sphinx configuration for the GEMINA-DEC documentation (MyST Markdown pages)."""

project = "GEMINA-DEC"
author = "GEMINA-DEC developers"
copyright = "2026, GEMINA-DEC developers"
release = "0.1.0"
version = "0.1"

extensions = ["sphinx.ext.mathjax", "myst_parser", "sphinx_copybutton"]
myst_enable_extensions = ["dollarmath", "colon_fence", "deflist"]
myst_heading_anchors = 3
source_suffix = {".md": "markdown"}
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "README.md"]
nitpicky = True
html_theme = "furo"
html_title = "GEMINA-DEC"
