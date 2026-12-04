"""
Every document explains its abbreviations: at their first occurrence in that
document, in the same paragraph (or, after a heading, in the paragraph below
it), or in a table of symbols and abbreviations before it. Each document
stands alone. Latin abbreviations are written out ("for example", "that is").

The text checked is the prose: code blocks, code spans, URLs, link targets
and HTML comments are left out, since identifiers such as `proton_se` are
names, not abbreviations.
"""

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
DOCUMENTS = sorted(
    [REPO / "README.md", REPO / "SECURITY.md", REPO / "tests" / "README.md",
     REPO / "tests" / "reference_data" / "README.md", *(REPO / "docs").rglob("*.md")])

#: abbreviation -> what its explanation must contain (case-insensitive)
ABBREVIATIONS = {
    "SE": r"standard error",
    "SD": r"standard deviation",
    "95 % interval": r"confidence interval",
    "MD": r"molecular[- ]dynamics",
    "CpHMD": r"constant-pH molecular dynamics",
    "CSV": r"comma-separated",
    "NPZ": r"NumPy",
    "XVG": r"plot file|Grace",
    "API": r"application programming interface",
    "CLI": r"command-line interface",
    "DOI": r"digital object identifier",
    "SI": r"Supporting Information",
    "RMSE": r"root-mean-square error",
    "NaN": r"not a number",
    "FFT": r"fast Fourier transform",
    "MB": r"megabyte",
    "GB": r"gigabyte",
    "pKa": r"half[- ]protonated|dissociation constant",
    "ns": r"nanosecond",
    "ps": r"picosecond",
}
LATIN = {r"\be\.g\.": "for example", r"\bi\.e\.": "that is", r"\bvs\.?(?=\s)": "against"}


def prose(path: Path) -> str:
    """The text of a Markdown file without code, URLs, link targets and comments."""
    text = path.read_text(encoding="utf-8")
    text = re.sub(r"<!--.*?-->", " ", text, flags=re.S)
    text = re.sub(r"```.*?```", " ", text, flags=re.S)
    text = re.sub(r"`[^`\n]*`", " ", text)
    text = re.sub(r"!\[[^\]]*\]", " ", text)                 # image alt text (badges)
    text = re.sub(r"\]\([^)]*\)", "]", text)                 # keep link text, drop target
    text = re.sub(r"<https?://[^>]*>|https?://\S+", " ", text)
    return text


def explained(text: str, abbreviation: str, meaning: str) -> bool:
    """Whether the meaning is given before the end of the paragraph of the first use."""
    first = re.search(rf"(?<![\w-]){re.escape(abbreviation)}(?![\w-])", text)
    if first is None:
        return True
    end = text.find("\n\n", first.start())
    line_start = text.rfind("\n", 0, first.start()) + 1
    if text[line_start:].lstrip().startswith("#") and end != -1:   # a heading: the paragraph below
        following = text.find("\n\n", end + 2)
        end = following
    window = re.sub(r"\s+", " ", text if end == -1 else text[:end])     # across line breaks
    return re.search(meaning, window, flags=re.I) is not None


@pytest.mark.parametrize("path", DOCUMENTS, ids=lambda p: str(p.relative_to(REPO)))
def test_abbreviations_are_explained_at_their_first_use(path):
    text = prose(path)
    missing = [a for a, meaning in ABBREVIATIONS.items() if not explained(text, a, meaning)]
    assert not missing, f"{path.relative_to(REPO)}: explain {missing} at their first use"


@pytest.mark.parametrize("path", DOCUMENTS, ids=lambda p: str(p.relative_to(REPO)))
def test_latin_abbreviations_are_written_out(path):
    text = prose(path)
    found = {plain for pattern, plain in LATIN.items() if re.search(pattern, text)}
    assert not found, f"{path.relative_to(REPO)}: write {sorted(found)} instead"


def test_the_check_finds_a_missing_explanation():
    """The checker itself: a first use without its meaning fails, with it passes."""
    assert not explained("The SE is small.\n\nThe standard error (SE) again.", "SE", "standard error")
    assert explained("The standard error (SE) is small.\n\nSE again.", "SE", "standard error")
    assert explained("## CSV files\n\nComma-separated values (CSV) tables.", "CSV", "comma-separated")
    assert explained("No abbreviation here.", "SE", "standard error")
    assert explained("The standard\nerror (SE) wraps.", "SE", "standard error")
    assert "proton_se" not in prose_of("Column `proton_se` and [a link](https://x.org/SE).")
    assert "DOI" not in prose_of("[![DOI](https://zenodo.org/badge.svg)](https://doi.org/x)")


def prose_of(markdown: str) -> str:
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False, encoding="utf-8") as f:
        f.write(markdown)
    try:
        return prose(Path(f.name))
    finally:
        Path(f.name).unlink()
