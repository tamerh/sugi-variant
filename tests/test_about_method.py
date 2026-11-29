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


def test_method_shows_both_preprints():
    html = _get("/method")
    assert html.count('class="preprint-card"') == 2
    assert 'id="preprint-variant"' in html and 'id="preprint-atlas"' in html
    assert "Sugi Variant: A Deterministic" in html
    assert "Sugi Atlas: A Comprehensive" in html
    # Each paper is reproduced with its own scoped typography.
    assert 'class="preprint-doc"' in html and 'class="atlas-preprint"' in html
    assert "/static/preprint/atlas/main.css" in html
    # The old "since publication, extra datasets ..." note is gone; the sentence that
    # opened it must not come back. (The phrase "additional datasets" occurs inside the
    # Atlas paper itself, which is a fixed artifact.)
    assert "This is the Sugi Variant preprint" not in html
    # The top message states the relationship briefly: same pipeline, combined, new
    # preprint to follow. (Normalised: the template wraps the sentence.)
    text = " ".join(html.split())
    assert "same deterministic pipeline" in text
    assert "combined under Sugi Atlas" in text
    assert "new preprint covering the combined system will follow" in text


def test_method_has_both_layouts():
    """Side by side is the default (trial), stacked remains one link away; below
    1100px CSS collapses it to one column."""
    side = _get("/method")
    assert 'class="preprint-duo is-side"' in side
    stacked = _get("/method?layout=stacked")
    assert 'class="preprint-duo is-stacked"' in stacked
