"""Sphinx settings. Build with: uv run --group docs sphinx-build -W docs docs/_build"""
import re
import sys
from importlib.metadata import version as installed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1]))

project = "fmmgen"
author = "Ryan Pepper"
copyright = author
version = release = installed("fmmgen")

extensions = ["myst_parser", "sphinx.ext.autodoc", "sphinx.ext.mathjax", "sphinx_copybutton"]
myst_enable_extensions = ["dollarmath", "amsmath", "colon_fence", "linkify"]
myst_heading_anchors = 3
exclude_patterns = ["_build"]
suppress_warnings = ["myst.header"]   # REFERENCES.md is included below a heading of its page

default_role = "code"   # docstrings write code as `this`
autodoc_member_order = "bysource"
autodoc_typehints = "none"
nitpicky = False

html_theme = "furo"
html_title = f"fmmgen {release}"
html_baseurl = "https://rpep.dev/fmmgen/"
html_theme_options = {
    "source_repository": "https://github.com/rpep/fmmgen/",
    "source_branch": "master",
    "source_directory": "docs/",
}

_ARGUMENT = re.compile(r"^((?:\w|\\_)+(?:, (?:\w|\\_)+)*): (.*)")


def arguments(app, what, name, obj, options, lines):
    """Docstrings here are plain text, with lines like `order: expansion order.` for arguments: make a list of those."""
    out, inside, literal = [], False, False
    for line in lines:
        if literal and line.startswith(" "):
            out.append(line)
            continue
        literal = line.endswith("::") or literal and not line
        # |n| and *.c are not markup, except in `code`.
        line = "`".join(s if k % 2 else re.sub(r"([|*_])", r"\\\1", s) for k, s in enumerate(line.split("`")))
        found = _ARGUMENT.match(line)
        if found:
            if not inside:
                out.append("")
            line, inside = f":param {re.sub(r'[ ]|\\', '', found[1])}: {found[2]}", True
        elif inside and line and not line.startswith(" "):   # an ordinary sentence after the list
            out.append("")
            inside = False
        out.append(line)
    lines[:] = out


def setup(app):
    app.connect("autodoc-process-docstring", arguments)
