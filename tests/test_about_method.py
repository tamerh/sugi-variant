"""The About page: a short description, then the method.

They used to be two pages telling overlapping stories (and About carried a sources table
that every page already has). One page now; /method is a 301 into its anchor.
"""
from __future__ import annotations

from starlette.testclient import TestClient

import app as A


def _get(path, **kw):
    return TestClient(A.app).get(path, **kw)


def test_about_describes_both_kinds_of_page():
    html = _get("/about").text
    assert "About Sugi Atlas" in html
    assert "variant page" in html and "gene, disease or drug page" in html
    assert "Deterministic, not generated" in html
    assert "does not compute a verdict" in html


def test_about_has_no_sources_table():
    """Sources live on the pages themselves; the About table duplicated them."""
    html = _get("/about").text
    assert 'id="sources"' not in html
    assert "This page pulls from" not in html


def test_about_carries_the_method_and_both_preprints():
    r = _get("/about")
    html = r.text
    assert 'id="method"' in html
    assert html.count('class="preprint-card"') == 2
    assert 'id="preprint-variant"' in html and 'id="preprint-atlas"' in html
    assert 'class="preprint-doc"' in html and 'class="atlas-preprint"' in html
    text = " ".join(html.split())
    assert "same deterministic pipeline" in text
    assert "combined under Sugi Atlas" in text
    assert "new preprint covering the combined system will follow" in text


def test_method_redirects_into_the_about_anchor():
    r = _get("/method", follow_redirects=False)
    assert r.status_code == 301
    assert r.headers["location"].endswith("/about#method")


def test_both_layouts_exist():
    assert 'class="preprint-duo is-side"' in _get("/about").text
    assert 'class="preprint-duo is-stacked"' in _get("/about?layout=stacked").text
