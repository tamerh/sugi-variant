"""The About and Method pages after the rename.

Both described a second site ("Sugi Atlas is the per-variant companion to Sugi Atlas",
after the rename) or only the variant corpus. They now describe one product with two
corpora, and Method names the preprint it shows and says how it relates to Atlas.
"""
from __future__ import annotations

from starlette.testclient import TestClient

import app as A


def _get(path):
    return TestClient(A.app).get(path).text


def test_about_describes_both_corpora():
    html = _get("/about")
    assert "About Sugi Atlas" in html
    assert "variant page" in html and "entity page" in html
    assert "gene, disease or drug" in html
    # The old self-reference (a companion to a site of the same name) is gone.
    assert "companion to" not in html


def test_about_keeps_the_two_rules_that_matter():
    html = _get("/about")
    assert "not generated" in html          # deterministic, no model text
    assert "does not compute a verdict" in html


def test_method_names_its_preprint_and_places_it_in_atlas():
    html = _get("/method")
    assert "Sugi Variant preprint" in html
    assert "now part of" in html and "Sugi Atlas" in html
    assert "updated preprint" in html
