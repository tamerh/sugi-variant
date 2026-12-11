"""Resolution index: coordinate normalization + key→VCV lookup across all three
arrival keys. Builds an in-memory index from synthetic records (no biobtree)."""
from sugivariant import index as IX


def _rec(vcv, gene, slugs, hgvs_p, hgvs_c, rsid, coord, cls="Pathogenic"):
    return {"variation_id": vcv, "gene_symbol": gene, "canonical_slug": slugs[0],
            "slugs": slugs, "hgvs_p": hgvs_p, "hgvs_c": hgvs_c, "classification": cls,
            "review_status": "criteria provided, single submitter", "rsid": rsid,
            "coordinate": coord, "conditions": [{"name": "Cowden syndrome 1"}],
            "concordance": {"consensus": None, "flags": []}}


def _db():
    conn = IX.open_db(":memory:")
    IX.index_gene(conn, "PTEN", recs=[
        _rec("7829", "PTEN", ["pten-p-arg130gln", "pten-c-389g-a"],
             "p.Arg130Gln", "c.389G>A", "rs121909229", "10:87933148:G:A")])
    return conn


def test_norm_coordinate():
    assert IX.norm_coordinate("10:87933148:G:A") == "10:87933148:G:A"
    assert IX.norm_coordinate("chr10-87933148-g-a") == "10:87933148:G:A"
    assert IX.norm_coordinate("PTEN R130Q") is None
    assert IX.norm_coordinate("rs1") is None


def test_lookup_all_three_key_schemes():
    c = _db()
    for key in ["rs121909229",            # rsID
                "10:87933148:g:a",         # coordinate (lookup lowercases)
                "pten-r130q",              # 1-letter short
                "pten-p-arg130gln",        # canonical p. slug
                "pten-c-389g-a",           # c. slug
                "pten-arg130gln"]:         # bare p. form
        hits = IX.lookup(c, key)
        assert len(hits) == 1 and hits[0]["slug"] == "pten-p-arg130gln", key
    assert IX.lookup(c, "pten-r130w") == []          # different residue → no hit


def test_reindex_is_idempotent():
    c = _db()
    IX.index_gene(c, "PTEN", recs=[
        _rec("7829", "PTEN", ["pten-p-arg130gln", "pten-c-389g-a"],
             "p.Arg130Gln", "c.389G>A", "rs121909229", "10:87933148:G:A")])
    assert IX.stats(c)["variants"] == 1                # no duplicate rows
    assert len(IX.lookup(c, "rs121909229")) == 1


# ── gene_meta ↔ variant consistency ───────────────────────────────────────────
# gene_meta used to be keyed on the ENUMERATED gene while rows are filed under
# r["gene_symbol"] (taken from the HGVS transcript). The two diverged, producing
# 1,067 "phantom" genes that claimed 46,944 variants they had no rows for — each a
# public URL that fell through to an unbounded live build and was advertised by
# type-ahead. These tests pin the invariant.
def _mkdb():
    import sqlite3

    from sugivariant.index import SCHEMA
    c = sqlite3.connect(":memory:")
    c.row_factory = sqlite3.Row
    c.executescript(SCHEMA)
    return c


def _add(c, vcv, gene):
    c.execute("INSERT INTO variant VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
              (vcv, gene, f"slug{vcv}", None, None, "VUS", "criteria provided", 1,
               None, None, None, None))


def test_reconcile_gene_meta_fixes_phantoms_counts_and_gaps():
    from sugivariant.index import gene_known_empty, reconcile_gene_meta
    c = _mkdb()
    for vcv, gene in [(1, "TTN"), (2, "TTN"), (3, "TTN"), (4, "NEWGENE")]:
        _add(c, vcv, gene)
    c.executemany("INSERT INTO gene_meta VALUES(?,?)",
                  [("TTN-AS1", 6410),      # phantom: claims rows it does not have
                   ("TTN", 2),             # undercount: rows were filed here from elsewhere
                   ("GONEGENE", 0)])       # legitimately enumerated-empty
    c.commit()

    phantom, added, fixed = reconcile_gene_meta(c)
    assert (phantom, added, fixed) == (1, 1, 1)

    meta = dict(c.execute("SELECT gene, n FROM gene_meta").fetchall())
    assert meta["TTN-AS1"] == 0          # phantom zeroed
    assert meta["TTN"] == 3              # count corrected
    assert meta["NEWGENE"] == 1          # missing row added
    assert meta["GONEGENE"] == 0         # negative marker preserved

    # the phantom is now gated, a real gene is not, and an unseen gene may still build
    assert gene_known_empty(c, "TTN-AS1") is True
    assert gene_known_empty(c, "GONEGENE") is True
    assert gene_known_empty(c, "TTN") is False
    assert gene_known_empty(c, "NEVERSEEN") is False


def test_index_gene_writes_meta_for_the_symbol_rows_are_filed_under():
    """A record whose gene_symbol differs from the enumerated gene must not leave the
    enumerated name claiming variants it has no rows for."""
    from sugivariant.index import index_gene
    c = _mkdb()
    recs = [{"variation_id": 11, "gene_symbol": "TTN", "canonical_slug": "ttn-p-x1y",
             "classification": "VUS", "review_status": "criteria provided", "conditions": []}]
    index_gene(c, "TTN-AS1", recs)          # enumerated as TTN-AS1, filed under TTN
    meta = dict(c.execute("SELECT gene, n FROM gene_meta").fetchall())
    assert meta.get("TTN") == 1, meta
    assert meta.get("TTN-AS1") == 0, f"enumerated name must not claim rows: {meta}"


def test_live_index_gene_meta_matches_variant_rows():
    """Invariant on the real index, when present: no gene_meta row may claim a count
    that the variant table does not actually hold."""
    import os
    import pathlib
    import sqlite3

    import pytest
    # The corpus lives outside the repo and differs per machine, so the path comes from
    # the environment; the local operations script exports it. Without it these tests
    # skip rather than assert against a path that is one deployment's layout.
    db = os.environ.get("INDEX_DB") or "cache/index.db"
    if not pathlib.Path(db).exists():
        pytest.skip(f"no index at {db}")
    c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    bad = c.execute("SELECT COUNT(*) FROM gene_meta m WHERE m.n != "
                    "(SELECT COUNT(*) FROM variant v WHERE v.gene = m.gene)").fetchone()[0]
    missing = c.execute("SELECT COUNT(*) FROM (SELECT DISTINCT gene FROM variant v WHERE NOT "
                        "EXISTS (SELECT 1 FROM gene_meta m WHERE m.gene = v.gene))").fetchone()[0]
    c.close()
    assert bad == 0, f"{bad} gene_meta rows disagree with the variant table"
    assert missing == 0, f"{missing} genes have variants but no gene_meta row"


# ── a rebuilt gene must not keep rows for VCVs it no longer produces ─────────
# The build collapses VCVs that encode the same protein change onto one page. The
# dropped VCV's old index row and alias used to survive; because alias is keyed
# (key, vcv), the stale key -> dropped VCV row lived beside extra_aliases
# key -> survivor, and lookup could pick the VCV with no page (TTN 2026-12-04).
def test_reindex_purges_a_dropped_vcv_and_repoints_its_keys():
    conn = IX.open_db(":memory:")
    dropped = _rec("535456", "TTN", ["ttn-c-102030t-g"], "p.Ser34010Arg",
                   "c.102030T>G", "rs1", "2:178000000:T:G")
    survivor = _rec("165653", "TTN", ["ttn-p-ser34010arg"], "p.Ser34010Arg",
                    "c.102028A>C", "rs2", "2:178000001:A:C")
    IX.index_gene(conn, "TTN", recs=[dropped])
    assert IX.lookup(conn, "ttn-c-102030t-g")[0]["vcv"] == 535456

    # the next build keeps only the survivor; the dropped VCV's c-slug is an alias
    IX.index_gene(conn, "TTN", recs=[survivor],
                  extra_aliases={"ttn-c-102030t-g": 165653},
                  drop_vcvs=[535456])
    assert conn.execute("SELECT COUNT(*) FROM variant WHERE vcv=535456").fetchone()[0] == 0
    hits = IX.lookup(conn, "ttn-c-102030t-g")
    assert [h["vcv"] for h in hits] == [165653]
    assert IX.lookup(conn, "ttn-p-ser34010arg")[0]["vcv"] == 165653


def test_reindex_leaves_another_genes_rows_alone():
    conn = IX.open_db(":memory:")
    other = _rec("1", "BRCA1", ["brca1-p-cys61gly"], "p.Cys61Gly",
                 "c.181T>G", "rs3", "17:43000000:C:G")
    IX.index_gene(conn, "BRCA1", recs=[other])
    IX.index_gene(conn, "TTN", recs=[_rec("2", "TTN", ["ttn-p-ser34010arg"],
                                          "p.Ser34010Arg", "c.1A>C", "rs4", "2:1:A:C")])
    assert IX.lookup(conn, "brca1-p-cys61gly")[0]["vcv"] == 1


def test_dup_aliases_derives_the_coordinate_before_enrichment():
    """enriched_records dedupes before attach_enrichment, so a collapsed record has
    no `coordinate` yet; without deriving it the GRCh38 key the dropped VCV used to
    be indexed under is lost (198 TTN coordinate URLs, 2026-12-04)."""
    dropped = {"variation_id": "535456", "gene_symbol": "TTN",
               "canonical_slug": "ttn-c-102030t-g", "slugs": ["ttn-c-102030t-g"],
               "hgvs_c": "c.102030T>G", "hgvs_p": "p.Ser34010Arg",
               "chromosome": "2", "position_vcf": "178554496",
               "ref_allele": "T", "alt_allele": "G", "assembly": "GRCh38"}
    keys = {k.lower(): v for k, v in IX.dup_aliases([(dropped, 165653)]).items()}
    assert keys.get("2:178554496:t:g") == 165653
    assert keys.get("ttn-c-102030t-g") == 165653


def test_legacy_other_names_become_gene_qualified_aliases():
    rec = _rec("1", "BRCA1", ["brca1-p-cys61gly"], "p.Cys61Gly", "c.181T>G",
               "rs3", "17:43000000:C:G")
    rec["other_names"] = ["300T>G", "NP_009225.1:p.Cys61Gly"]
    keys = IX.variant_keys(rec)
    assert "brca1-300t-g" in keys                 # gene-qualified: never bare
    assert "300t>g" not in keys and "300t-g" not in keys
    assert "brca1-np-009225-1-p-cys61gly" in keys
    assert "np_009225.1:p.cys61gly" in keys       # accession-qualified: unique as typed
