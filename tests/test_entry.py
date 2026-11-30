"""Phase 3b: the entry page and the one resolver behind it.

The entry page is a hero and two cards; the resolver is the part with rules. Variant
pages and Atlas pages keep their URLs, so "where does this search go" has to be
answerable from the corpora, not from a path prefix.
"""
from __future__ import annotations

import gzip
import pickle
import sqlite3

import pytest
from starlette.testclient import TestClient

import app as A
from sugivariant import atlas_corpus as AC
from sugivariant import atlas_web as ATW

FRAGMENT = (
    '<article class="entity-page" data-entity-type="gene">'
    '<div class="container container-wide">'
    '<p class=breadcrumb><a href=/atlas/>Atlas</a></p>'
    '<header class=entity-header><h1>BRCA1</h1></header>'
    '<div class=entity-layout><div class=entity-main><div class=entity-body>'
    '<h2 id=summary>Summary</h2><p>Context.</p></div></div></div>'
    '<footer class=entity-footer><h3>About this page</h3></footer>'
    '</div></article>'
)


@pytest.fixture()
def corpus(tmp_path, monkeypatch):
    cache = tmp_path / "cache"
    (cache / "gene").mkdir(parents=True)
    for slug in ("BRCA1", "BRCA1-OT1"):
        rec = {"schema": "sugi-atlas-entity/1", "type": "gene", "slug": slug,
               "title": f"{slug} gene", "canonical": f"https://sugi.bio/atlas/gene/{slug}/",
               "body_html": FRAGMENT, "body_md": f"# {slug}\n\n## Summary\n\nContext.\n",
               "sections": [], "frag_sha": "a", "md_sha": "b", "bytes": len(FRAGMENT)}
        with gzip.open(cache / "gene" / f"{slug}.pkl.gz", "wb") as f:
            pickle.dump(rec, f)
    index = tmp_path / "atlas_index.db"
    conn = sqlite3.connect(index)
    conn.executescript(
        "CREATE TABLE entity(type TEXT, slug TEXT, path TEXT, title TEXT, canonical TEXT,"
        " frag_sha TEXT, md_sha TEXT, bytes INTEGER, sections TEXT, PRIMARY KEY(type,slug));"
        "CREATE TABLE alias(key TEXT, type TEXT, slug TEXT, name TEXT);"
        "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);")
    for slug in ("BRCA1", "BRCA1-OT1"):
        conn.execute("INSERT INTO entity VALUES(?,?,?,?,?,?,?,?,?)",
                     ("gene", slug, f"gene/{slug}.pkl.gz", f"{slug} gene", None,
                      "a", "b", len(FRAGMENT), "[]"))
    conn.commit()
    conn.close()
    keys = ("ROOT", "REDIRECTS", "CACHE", "INDEX", "ENABLED", "RELEASE",
            "RELEASE_MODE", "_lru", "_lru_bytes", "_tls", "_redirects", "_sha_cache")
    saved = {k: getattr(ATW, k) for k in keys}
    ATW.configure(AC.describe(cache, index))
    yield
    for k, v in saved.items():
        setattr(ATW, k, v)


@pytest.fixture()
def client(corpus, monkeypatch):
    # No variant index in these tests: the variant resolvers answer "nothing".
    monkeypatch.setattr(A, "_index", lambda: None)
    monkeypatch.setattr(A, "resolve_query", lambda q: ("unparsed", q, []))
    monkeypatch.setattr(A, "_sv_lookup", lambda q: [])
    return TestClient(A.app)


def test_a_disease_name_goes_to_its_atlas_page(client):
    r = client.get("/", params={"q": "BRCA1-OT1"}, follow_redirects=False)
    assert r.status_code == 307
    assert r.headers["location"].endswith("/atlas/gene/BRCA1-OT1/")


def test_several_entities_render_a_labelled_list_not_a_guess(client):
    r = client.get("/", params={"q": "BRCA1"})
    assert r.status_code == 200
    # Grouped by page kind, so the kind is the heading and not a pill on every row.
    assert ">Genes " in r.text
    assert ">Genes, diseases" not in r.text
    assert "/atlas/gene/BRCA1-OT1/" in r.text


def test_a_true_miss_is_still_the_no_page_result(client):
    r = client.get("/", params={"q": "zzzqqq9"})
    assert r.status_code == 200
    assert "No page for" in r.text


def test_a_variant_hit_still_wins_and_redirects_as_before(client, monkeypatch):
    monkeypatch.setattr(A, "resolve_query", lambda q: (
        "variant", q, [{"kind": "variant", "gene": "PTEN",
                        "canonical_slug": "pten-p-arg130gln", "hgvs_p": "p.Arg130Gln",
                        "hgvs_c": "c.389G>A", "classification": "Pathogenic",
                        "review_status": "reviewed by expert panel"}]))

    r = client.get("/", params={"q": "PTEN R130Q"}, follow_redirects=False)
    assert r.status_code == 307
    assert r.headers["location"].endswith("/pten-p-arg130gln")


def test_the_entry_page_shows_both_corpora(client):
    r = client.get("/")
    assert r.status_code == 200
    assert "Variant pages" in r.text
    assert "Genes, diseases &amp; drugs" in r.text
    assert "hero-chip-entity" in r.text      # an entity example, not styled as a drug
    assert "/atlas/drug/imatinib/" in r.text
    assert "genes with variants" in r.text   # the two gene counts are not confused


def test_an_atlas_gene_page_points_back_at_its_variant_pages(corpus, monkeypatch):
    monkeypatch.setattr(A, "_index", lambda: object())
    monkeypatch.setattr(A.IX, "gene_count", lambda conn, gene: 7)
    client = TestClient(A.app)
    r = client.get("/atlas/gene/BRCA1/")
    assert r.status_code == 200
    # A light link beside the gene badge, not a full-width box above the page.
    assert 'class="entity-variant-link"' in r.text
    assert "7 variant pages" in r.text
    assert 'href="/gene/BRCA1"' in r.text


def test_a_gene_offers_both_pages_with_different_badges(corpus, monkeypatch):
    """The variant list and the gene page are different destinations; the box has to
    offer both, and the badge has to say which is which."""
    monkeypatch.setattr(A, "_index", lambda: object())
    monkeypatch.setattr(A.IX, "suggest", lambda conn, q, limit=8: [
        {"kind": "gene", "url": "gene/BRCA1", "label": "BRCA1",
         "sub": "11,591 variants"}])
    client = TestClient(A.app)
    d = client.get("/suggest.json", params={"q": "BRCA1"}).json()
    variants = [i for i in d if i["badge"] == "variants"]
    genes = {i["url"] for i in d if i["badge"] == "gene"}
    assert variants[0]["url"] == "gene/BRCA1"
    assert variants[0]["sub"] == "11,591"
    assert "atlas/gene/BRCA1/" in genes


# ── the "known gene, no variants" path ────────────────────────────────────────
def test_gene_without_variants_is_a_404_not_a_500(monkeypatch):
    """`_gene_hub_context` returns an HTMLResponse for a real gene with no variant
    pages. Both call sites must pass it through: prod spent a week returning 500s
    because the old code splatted it into `_render(**ctx)`."""
    from fastapi.responses import HTMLResponse as _HTML

    monkeypatch.setattr(A, "_gene_hub_context",
                        lambda g: _HTML("<html>no variants</html>", status_code=404))
    client = TestClient(A.app)
    r = client.get("/gene/C6orf89")
    assert r.status_code == 404
    assert "no variants" in r.text
    md = client.get("/gene/C6orf89.md")
    assert md.status_code == 404
    assert "No variant pages" in md.text


def test_no_variants_page_keeps_the_corpus_casing(monkeypatch):
    """The Atlas slug is case-sensitive (C6orf89); an uppercased symbol would link to a
    404 on the Atlas side. The page must show and link the casing the corpus stores."""
    import sugivariant.build as B

    monkeypatch.setattr(A, "_index", lambda: None)
    monkeypatch.setattr(A, "_records", lambda g: [])
    monkeypatch.setattr(B, "_hgnc_id", lambda g: "HGNC:21114")
    monkeypatch.setattr(A.ATW, "canonical_slug", lambda sym: "C6orf89")
    r = TestClient(A.app).get("/gene/C6orf89")
    assert r.status_code == 404
    assert "C6orf89" in r.text and "C6ORF89" not in r.text
    assert "/atlas/gene/C6orf89/" in r.text


def test_variant_search_redirects_to_the_one_search_page():
    """The app sees /variant/search as /search (nginx strips the prefix); the page
    itself lives at /atlas/search/."""
    r = TestClient(A.app).get("/search", follow_redirects=False)
    assert r.status_code == 301
    assert r.headers["location"].endswith("/atlas/search/")
