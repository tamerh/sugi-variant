"""Phase 3c: the header is one file with three menu variants, and the name is Atlas.

The menu is a product decision still in review, so the test is not "the menu looks
right" — it is that each variant renders its own shape, that the drawer gets the flat
list in every variant, and that a page is highlighted as the section it belongs to.
"""
from __future__ import annotations

import app as A

HOME_CTX = dict(base="", n_variants=1, n_genes=1, n_flagged=0, n_entities=0,
                n_entity_genes=0, n_diseases=0, n_drugs=0)


def _home(variant, nav="home"):
    return A.env.get_template("home.html").render(menu_variant=variant, nav=nav,
                                                  **HOME_CTX)


def test_flat_lists_every_link_and_has_no_dropdown():
    html = _home("flat")
    for label in ("Variants", "Genes", "Diseases", "Drugs", "About"):
        assert f">{label}</a>" in html, label
    assert ">Method</a>" not in html          # Method is a section of About now
    assert ">Sets</a>" not in html            # Sets is a button on the variant index
    assert "nav-dd" not in html


def test_browse_keeps_the_first_tier_in_a_dropdown():
    html = _home("browse")
    assert "Browse" in html
    assert 'href="/atlas/gene/"' in html        # inside the panel
    # Sets, Method, About stay on the bar, outside the dropdown.
    assert html.count('class="site-nav-link') >= 3
    assert "nav-flat-mob" in html               # the drawer copy exists


def test_context_shows_the_section_you_are_in():
    html = _home("context", nav="atlas_gene")
    assert 'class="site-nav-link active" href="/atlas/gene/"' in html
    # ... and the rest is in Browse, not on the bar.
    assert html.count('class="site-nav-link active"') == 1


def test_home_counts_as_the_variant_browser_for_highlighting():
    cur = A.env.globals["current_nav_key"]
    assert cur("home") == "genes"
    assert cur("variant") == "genes"
    assert cur("atlas_disease") == "atlas_disease"


def test_the_site_is_named_atlas():
    html = _home("browse")
    assert "Sugi Atlas" in html
    assert "Sugi Variant" not in html
    # The <title> suffix uses the same name, so it cannot drift from the header.
    assert "<title>Sugi Atlas</title>" in html


def test_the_variant_index_carries_the_sets_button(monkeypatch):
    from starlette.testclient import TestClient

    monkeypatch.setattr(A, "_index", lambda: object())
    monkeypatch.setattr(A.IX, "directory_genes", lambda conn: [])
    html = TestClient(A.app).get("/genes").text
    assert 'class="btn btn-ghost"' in html and 'href="/set"' in html
    assert "Compare a set" in html
