"""Sphinx configuration for the SEMA documentation.

The ``sema`` package (``python/sema``) is documented with autodoc. Its heavy or unavailable dependencies are
mocked, so the build needs only Sphinx, the theme, myst-parser and numpy. The command-line scripts in ``scripts/``
are documented by ``_ext/gen_scripts.py``, which reads them with :mod:`ast` and never imports or runs them.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "python"))   # the sema package
sys.path.insert(0, os.path.join(HERE, "_ext"))           # local extensions

# -- Project information --------------------------------------------------------------------------------
project = "SEMA"
author = "David Nidever"
copyright = "2026, David Nidever"
release = "0.1.dev"

# -- General configuration ------------------------------------------------------------------------------
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.mathjax",
    "myst_parser",
    "gen_scripts",
]
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]
templates_path = []

# NumPy-style docstrings only
napoleon_google_docstring = False
napoleon_numpy_docstring = True
napoleon_use_param = True
napoleon_use_rtype = True

# autodoc: never run anything heavy at import; these packages are not needed to read the docstrings
autodoc_mock_imports = ["scipy", "pandas", "astropy", "giantlayers", "synspec"]
autodoc_default_options = {"members": True, "undoc-members": True, "show-inheritance": True,
                           "member-order": "bysource"}
autodoc_preserve_defaults = True

# MyST (for the design notes written in markdown)
myst_enable_extensions = ["dollarmath", "colon_fence"]
myst_heading_anchors = 3

# -- HTML output ----------------------------------------------------------------------------------------
html_theme = "furo"
html_title = "SEMA"
html_static_path = []
