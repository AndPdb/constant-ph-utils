"""
Sphinx configuration of the constant-ph-utils documentation.

The pages are the Markdown files of the repository, read by MyST-Parser, so
the same files serve GitHub and the built site, and their relative links work
in both. For that the source directory is the repository root, and only the
documents listed in ``include_patterns`` are read. Build from the repository
root:

    pip install -e ".[docs]"
    python -m sphinx -W --keep-going -b html -c docs . docs/_build/html

The API reference (docs/api-reference.md) is generated from the docstrings.
"""

import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))   # the package without installing it

from constant_ph_utils import __version__  # noqa: E402

project = "constant-ph-utils"
author = "Andrea Pasquadibisceglie"
copyright = "2026, Andrea Pasquadibisceglie"
version = release = __version__

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",     # Google-style docstrings (Args:, Returns:)
    "sphinx.ext.viewcode",
]

root_doc = "docs/index"
source_suffix = {".md": "markdown", ".rst": "restructuredtext"}
include_patterns = [
    "README.md",
    "SECURITY.md",
    "docs/**",
    "tests/README.md",
    "tests/reference_data/README.md",
]
exclude_patterns = [
    "docs/_build",
    "docs/README.md",          # included in docs/index.md
]

# GitHub-style anchors, so that links such as statistics.md#how-many-replicas
# resolve as they do on GitHub
myst_heading_anchors = 6

autodoc_member_order = "bysource"
autodoc_typehints = "description"
autodoc_default_options = {"members": True}
napoleon_google_docstring = True
napoleon_numpy_docstring = True

html_theme = "pydata_sphinx_theme"
html_title = f"constant-ph-utils {release}"
html_theme_options = {
    "github_url": "https://github.com/AndPdb/constant-ph-utils",
    "navigation_with_keys": False,
    "show_toc_level": 2,
}
html_sidebars = {"**": ["sidebar-nav-bs"]}


GITHUB_FILES = "https://github.com/AndPdb/constant-ph-utils/blob/main"
# A Markdown link (not an image) with a relative target and an optional anchor
_LINK = re.compile(r"(?<!!)(\[[^\]\n]*\])\(([^()\s#:]+)(#[^()\s]*)?\)")


def _link_other_files_to_github(app, docname, source):
    """
    Point the links to files that are not pages (code, folders) at GitHub.

    On GitHub such a link opens the file; in the built site it has no page to
    open, so it is rewritten to the file on GitHub. Links to pages and images
    are left alone.
    """
    folder = (Path(app.srcdir) / docname).parent

    def rewrite(match):
        text, target, anchor = match.group(1), match.group(2), match.group(3) or ""
        path = (folder / target).resolve()
        if target.endswith(".md") or not path.exists() or REPO not in path.parents:
            return match.group(0)
        kind = "tree" if path.is_dir() else "blob"
        url = f"{GITHUB_FILES.replace('/blob/', f'/{kind}/')}/{path.relative_to(REPO).as_posix()}"
        return f"{text}({url}{anchor})"

    source[0] = _LINK.sub(rewrite, source[0])


def _redirect_to_root_document(app, exception):
    """Write index.html at the top of the site, pointing at docs/index.html."""
    if exception is None and app.builder.format == "html":
        target = "docs/index.html"
        (Path(app.outdir) / "index.html").write_text(
            f'<!DOCTYPE html>\n<meta charset="utf-8">\n'
            f'<meta http-equiv="refresh" content="0; url={target}">\n'
            f'<link rel="canonical" href="{target}">\n'
            f'<a href="{target}">constant-ph-utils documentation</a>\n',
            encoding="utf-8")


def setup(app):
    app.connect("source-read", _link_other_files_to_github)
    app.connect("build-finished", _redirect_to_root_document)
