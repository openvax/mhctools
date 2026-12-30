"""Relative links and anchors in README.md and docs/ must resolve."""

import importlib.util
from pathlib import Path

_SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "check_docs_links.py"
_spec = importlib.util.spec_from_file_location("check_docs_links", _SCRIPT)
check_docs_links = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(check_docs_links)


def test_docs_links_resolve():
    errors = check_docs_links.check()
    assert not errors, "\n".join(errors)


def test_slug_matches_github_anchors():
    slug = check_docs_links.slug
    assert slug("score, value, and percentile_rank") == "score-value-and-percentile_rank"
    assert slug("Annotate a table (`predict-table`)") == "annotate-a-table-predict-table"
    assert slug("SMM and SMM-PMBEC") == "smm-and-smm-pmbec"


def test_collapsible_example_keeps_links_and_headings_in_prose_only(tmp_path, monkeypatch):
    monkeypatch.setattr(check_docs_links, "ROOT", tmp_path)
    monkeypatch.setattr(check_docs_links, "DOCS", tmp_path / "docs")
    guide = tmp_path / "README.md"
    guide.write_text("""# Example

??? note "Full output"
    ```json
    [
      "[not a link](inside.md)",
      "# Not a heading"
    ]
    ```

[A link on
two lines](after.md)
""")
    assert check_docs_links.anchors(guide) == {"example"}
    assert check_docs_links.check() == ["README.md: missing file: after.md"]
