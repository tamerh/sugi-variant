"""Persistent resolution index (SQLite).

A normalized lookup key → ClinVar VCV map, plus a light per-variant row. Built
OFFLINE in one pass over the genes (see build_index); the live app reads it for
instant resolution across all three supported arrival keys — rsID, GRCh38
coordinate (which has NO biobtree→ClinVar edge, so the index is the only path),
and GENE + HGVS/AA — and for a global disagreements list and the sitemap, without
rebuilding a gene just to resolve a query.

Scope: this is resolution + listing, NOT a page store. Rendering a page still
builds the gene (enrichment needs the per-gene caches); the index just tells the
app which VCV/slug a query means and whether a page exists at all.
"""
import os
import re
import sqlite3

from sugivariant.build import enriched_records
from sugivariant.slug import _norm, _norm_hgvs
from sugivariant.enrich import disagreement_flag, missense_short, review_stars
from sugivariant.enrich import refresh_record

SCHEMA = """
CREATE TABLE IF NOT EXISTS variant(
  vcv INTEGER PRIMARY KEY, gene TEXT, slug TEXT, hgvs_p TEXT, hgvs_c TEXT,
  classification TEXT, review_status TEXT, stars INTEGER, rsid TEXT, coordinate TEXT,
  primary_condition TEXT, flag TEXT);
CREATE TABLE IF NOT EXISTS alias(key TEXT, vcv INTEGER, PRIMARY KEY(key, vcv));
-- No index on alias(key): PRIMARY KEY(key, vcv) already indexes key as its leftmost
-- column, and every read filters on key alone, so the planner uses the PK as a COVERING
-- index. The separate ix_alias(key) it replaces was 599 MB of a 2.9 GB file, maintained
-- across 23M inserts and chosen by nothing.
-- alias(vcv) IS needed: index_gene deletes a gene's aliases by vcv before reinserting
-- them, and with no index that DELETE is a full SCAN of 23M rows -- once per gene, and
-- slower as the table grows. It measured 0.99s per gene at full size, i.e. hours of
-- scanning across a full build.
CREATE INDEX IF NOT EXISTS ix_alias_vcv ON alias(vcv);
CREATE INDEX IF NOT EXISTS ix_gene  ON variant(gene);
CREATE INDEX IF NOT EXISTS ix_flag  ON variant(flag);
CREATE TABLE IF NOT EXISTS gene_meta(gene TEXT PRIMARY KEY, n INTEGER);
"""


def open_db(path, check_same_thread=True, bulk=False):
    """A writable connection, schema applied.

    bulk=True tunes it for a full rebuild into a THROWAWAY file: WAL plus
    synchronous=OFF skips an fsync per commit, and index_gene commits once per gene.
    Only ever pass it for a build-and-swap, never for the live file -- it trades
    crash-durability for speed, which is free when the output is verified against the
    current index before it replaces anything, and reckless otherwise."""
    conn = sqlite3.connect(path, check_same_thread=check_same_thread)
    conn.row_factory = sqlite3.Row
    if bulk:
        conn.execute("PRAGMA journal_mode=WAL")
        conn.execute("PRAGMA synchronous=OFF")
        conn.execute("PRAGMA cache_size=-262144")      # 256 MB page cache
        conn.execute("PRAGMA temp_store=MEMORY")
    conn.executescript(SCHEMA)
    return conn


def open_ro(path):
    """Read-only connection for serving: mode=ro (never writes, no schema DDL). Open one per
    request thread so concurrent reads run in parallel rather than serialising on a shared
    connection — SQLite allows unlimited concurrent readers across separate connections."""
    conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True, check_same_thread=False)
    conn.row_factory = sqlite3.Row
    # A reindex writes this file in place, so a reader can meet a write lock. Without a
    # busy_timeout SQLite raises "database is locked" after Python's 5s default and that
    # surfaces as a 500; wait it out instead.
    # Sharded writers share this file. A gene with tens of thousands of VCVs holds the
    # write lock for its whole DELETE+INSERT, and another shard's 400-row chunk can
    # still wait longer than 2 minutes behind it (TTN, 2026-12-13: a shard died with
    # "database is locked" even after the statements were chunked). Wait up to 10
    # minutes instead of killing the worker.
    conn.execute("PRAGMA busy_timeout=600000")
    return conn


def norm_coordinate(s):
    """Normalize a user coordinate to the stored 'chr:pos:ref:alt' key (drop a
    'chr' prefix, uppercase alleles, accept ':' or '-' separators)."""
    s = (s or "").strip()
    m = re.match(r"^(?:chr)?([0-9xymt]+)[:\-](\d+)[:\-]([acgt]+)[:\-]([acgt]+)$", s, re.I)
    return f"{m.group(1)}:{m.group(2)}:{m.group(3).upper()}:{m.group(4).upper()}" if m else None


def variant_keys(rec):
    """All normalized resolution keys for a record: slug aliases, rsID, GRCh38
    coordinate, 1-letter short (R130Q), and the bare (operator-stripped) p./c.
    forms — mirrors the live resolver's _hgvs_keys so both paths agree."""
    keys = set(rec.get("slugs") or [])
    if rec.get("rsid"):
        keys.add(rec["rsid"].lower())
    # The ClinVar accession itself. A live record is reachable through the variant
    # table, but a VCV that the build collapsed into another page has no row at all,
    # so only an alias can make "VCV002902147" resolve. Also covers a duplicate whose
    # rsID differs from the page it collapsed into.
    vid = rec.get("variation_id") or rec.get("vcv")
    if vid is not None:
        try:
            keys.add(f"vcv{int(vid):09d}")
        except (TypeError, ValueError):
            pass
    if rec.get("coordinate"):
        keys.add(rec["coordinate"])
    g = _norm(rec["gene_symbol"])
    short = missense_short(rec.get("hgvs_p"))
    if short:
        keys.add(f"{g}-{_norm_hgvs(short)}")
    for form in (rec.get("hgvs_p"), rec.get("hgvs_c")):
        if form:
            keys.add(f"{g}-{_norm_hgvs(re.sub(r'^[pc][.]', '', form))}")  # operator-stripped
            keys.add(f"{g}-{_norm_hgvs(form)}")   # full form incl. c./p. — the pre-cap slug, so an
                                                  # over-long variant's old (uncapped) URL still resolves
    # ClinVar's legacy/non-HGVS names. Qualify by gene: a bare "300T>G" is not
    # unique across the corpus, and an alias that resolves to several variants is
    # worse than none. An accession-qualified name ("NP_009225.1:p.Cys61Gly") is
    # unique on its own, so it is indexed as typed too.
    for legacy in rec.get("other_names") or []:
        s = str(legacy).strip()
        if not s:
            continue
        keys.add(f"{g}-{_norm_hgvs(s)}")
        if re.match(r"^(NP|NM|NR|XM|XR|ENSP|ENST)_\d", s):
            keys.add(s.lower())
    return {k for k in keys if k}


def dup_aliases(duplicates):
    """Lookup keys of the VCVs a build collapsed into another's page, aimed at the
    VCV that kept the page. Their own HGVS is cited even though it has no record.

    `enriched_records` dedupes BEFORE `attach_enrichment`, so a collapsed record
    arrives without its `coordinate`; the coordinate is derived here, or the
    GRCh38 key those VCVs were previously indexed under would be dropped (TTN,
    2026-12-04: 198 coordinate URLs with no alias)."""
    from sugivariant.enrich import variant_coordinate
    out = {}
    for rec, survivor in duplicates or []:
        try:
            vcv = int(survivor)
        except (TypeError, ValueError):
            continue
        if not rec.get("coordinate"):
            try:
                rec["coordinate"] = variant_coordinate(rec)
            except Exception:
                pass
        for k in variant_keys(rec):
            out.setdefault(k, vcv)
    return out


def index_gene(conn, gene, recs=None, extra_aliases=None, drop_vcvs=None):
    """(Re)index one gene: replace its rows + aliases. Returns the record count.

    `extra_aliases` maps a lookup key to a VCV that DOES have a row — used for the
    VCVs the build collapsed into another's page. Their own HGVS never becomes a
    record, so without this an exact citation of it ("BRCA1 c.68_69del") finds
    nothing even though the variant is served one slug away."""
    recs = recs if recs is not None else (enriched_records(gene) or [])
    cur = conn.cursor()
    vcvs = [int(r["variation_id"]) for r in recs if r.get("variation_id")]
    if vcvs:
        qs = ",".join("?" * len(vcvs))
        # Purge rows this build no longer produces. A VCV collapsed into another's
        # page used to keep its old row and aliases; because the alias table is keyed
        # on (key, vcv), the stale (key -> dropped VCV) row then survived alongside
        # the extra_aliases (key -> survivor) written below, and lookup could pick
        # the dropped VCV — whose page does not exist. That is a 404 for a URL whose
        # protein page is served under another slug (TTN, 2026-12-04: 233 of them).
        #
        # Only the VCVs THIS build collapsed (`drop_vcvs`) are purged, never every
        # row absent from the new record set: a carrier-gene build files a VCV under
        # the host symbol, so that row is legitimately absent from the host's own
        # enumeration and must survive (TTN-AS1 → TTN and friends).
        drop = [int(v) for v in (drop_vcvs or []) if v is not None]
        # Chunked deletes: a whale's 39k-parameter IN (...) is one long statement
        # that holds the write lock long enough for another shard to time out
        # ("database is locked", 2026-12-11). Short statements keep the window small.
        for chunk in (vcvs, drop):
            for i in range(0, len(chunk), 400):
                part = chunk[i:i + 400]
                qs = ",".join("?" * len(part))
                cur.execute(f"DELETE FROM alias WHERE vcv IN ({qs})", part)
                cur.execute(f"DELETE FROM variant WHERE vcv IN ({qs})", part)
    for r in recs:
        vcv = int(r["variation_id"])
        # Refresh before classifying: `recs` defaults to the pickles, whose concordance
        # readout can predate a fix to it. This is the one disagreement_flag() call site
        # that PERSISTS its answer (into variant.flag, read by slug_flags() for the /set
        # worklist and the similar-variants warning), so a stale category written here
        # survives on disk with no code path able to correct it.
        refresh_record(r)
        flag = disagreement_flag(r)
        cond = (r.get("conditions") or [{}])[0].get("name")
        cur.execute(
            "INSERT OR REPLACE INTO variant VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
            (vcv, r["gene_symbol"], r["canonical_slug"], r.get("hgvs_p"), r.get("hgvs_c"),
             r.get("classification"), r.get("review_status"), review_stars(r.get("review_status")),
             r.get("rsid"), r.get("coordinate"), cond, flag["category"] if flag else None))
        cur.executemany("INSERT OR IGNORE INTO alias VALUES(?,?)",
                        [(k.lower(), vcv) for k in variant_keys(r)])  # lookup() lowercases
    if extra_aliases:
        # Authoritative: a key that already points at a dropped VCV must be re-aimed
        # at the survivor, not ignored (PRIMARY KEY(key, vcv) lets both coexisting).
        keys = [k.lower() for k in extra_aliases]
        cur.executemany("DELETE FROM alias WHERE key=?", [(k,) for k in keys])
        cur.executemany("INSERT OR IGNORE INTO alias VALUES(?,?)",
                        [(k.lower(), int(v)) for k, v in extra_aliases.items()])
    # gene_meta must describe the rows AS FILED, not as enumerated. collect() takes
    # gene_symbol from the HGVS transcript, so enumerating TTN-AS1 files every row under
    # TTN; keying meta on the enumerated name produced 1,067 "phantom" genes claiming
    # 46,944 variants they had no rows for. Those URLs then fell through to an unbounded
    # live build, and suggest() advertised them. Recount every symbol this call touched.
    touched = {gene.upper()} | {str(r["gene_symbol"]).upper() for r in recs if r.get("gene_symbol")}
    for g in touched:
        n = cur.execute("SELECT COUNT(*) FROM variant WHERE gene=?", (g,)).fetchone()[0]
        cur.execute("INSERT OR REPLACE INTO gene_meta VALUES(?,?)", (g, n))
    conn.commit()
    return len(recs)


def reconcile_gene_meta(conn, log=None):
    """Rebuild gene_meta from the variant table — the single source of truth.

    Repairs an index built before index_gene recounted by filed symbol: phantom genes
    drop to n=0 (which also keeps them as a negative marker, so they are not
    re-enumerated), genes missing a row get one, and wrong counts are corrected.
    Returns (phantoms_zeroed, rows_added, counts_fixed)."""
    cur = conn.cursor()
    real = dict(cur.execute("SELECT gene, COUNT(*) FROM variant GROUP BY gene").fetchall())
    meta = dict(cur.execute("SELECT gene, n FROM gene_meta").fetchall())
    phantom = added = fixed = 0
    for g, n in meta.items():
        r = real.get(g, 0)
        if n == r:
            continue
        cur.execute("UPDATE gene_meta SET n=? WHERE gene=?", (r, g))
        if r == 0:
            phantom += 1
        else:
            fixed += 1
    for g, r in real.items():
        if g not in meta:
            cur.execute("INSERT OR REPLACE INTO gene_meta VALUES(?,?)", (g, r))
            added += 1
    conn.commit()
    if log:
        log(f"gene_meta reconciled: {phantom} phantom genes zeroed, "
            f"{added} missing rows added, {fixed} counts corrected")
    return phantom, added, fixed


def _records_from_pickle(gene):
    """A gene's stored records, or None if it has no pickle.

    The index needs twelve plain ClinVar columns plus `flag`, and flag is re-derived
    from the stored concordance by refresh_record() inside index_gene -- which reads a
    pickled record exactly as well as a freshly fetched one. So re-deriving a gene costs
    an AlphaMissense, SpliceAI, conservation, exon-model and gnomAD round trip per
    variant to fill columns that never touch them: measured 80x slower, with identical
    output over 30 genes (every variant row, alias and flag equal)."""
    import glob
    import gzip
    import pickle
    base = os.environ.get("CACHE_DIR", "cache")
    hits = glob.glob(os.path.join(base, "records", f"{gene}.pkl.gz"))
    if not hits:
        return None
    try:
        with gzip.open(hits[0], "rb") as f:
            recs = pickle.load(f)
        return recs if isinstance(recs, list) else None
    except Exception:
        return None


def dedupe_slugs(conn, apply=True):
    """One URL, one row.

    A protein slug collides when two ClinVar variations share a protein consequence but
    differ in their coding change: ABCD1 p.Ala364= is BOTH c.1092C>T (Likely benign) and
    c.1092C>G (Conflicting). Both variations get an index row carrying the same slug, so
    the gene hub lists p.Ala364= twice -- and BOTH rows link to /abcd1-p-ala364, which
    serves only the c.1092C>T record. Clicking the "Conflicting" row opens a page reading
    "Likely benign". The per-class totals on the hub are inflated by the duplicates too.

    No URL is missing: every colliding variation already has its own c-form key in
    `alias` and resolves correctly (verified: both VCVs alias-reachable in 400/400
    sampled collisions). So the repair is to LIST the loser under a key it already owns,
    not to mint a new one. The row kept at the contested slug is the one the page
    actually serves -- the lowest VCV, matching the record build's first-wins dedup.

    Runs as a pass over the finished index rather than per row: `variant` has no slug
    index, so a per-insert lookup would scan the table once per record. Returns the
    number of rows moved; `apply=False` only counts them.
    """
    # ONE scan. `variant` has no index on slug -- resolution goes through `alias`, whose
    # PRIMARY KEY(key, vcv) covers it -- so a per-collision "WHERE slug=?" would scan 4M
    # rows each time (measured: the pass did not finish in 10 minutes). Build the whole
    # slug->vcvs map in memory instead, then touch only the losers.
    cur = conn.cursor()
    by_slug = {}
    for vcv, slug in cur.execute("SELECT vcv, slug FROM variant"):
        by_slug.setdefault(slug, []).append(vcv)
    taken = set(by_slug)
    moved = 0
    for slug, vcvs in by_slug.items():
        if len(vcvs) < 2:
            continue
        for vcv in sorted(vcvs)[1:]:              # lowest VCV keeps the contested slug
            alt = None
            for (k,) in cur.execute("SELECT key FROM alias WHERE vcv=?", (vcv,)):
                # prefer the most specific free key it ALREADY owns (the c-form)
                if k != slug and k not in taken and (alt is None or len(k) > len(alt)):
                    alt = k
            if alt is None:
                continue                          # nothing free that it already owns
            taken.add(alt)
            moved += 1
            if apply:
                cur.execute("UPDATE variant SET slug=? WHERE vcv=?", (alt, vcv))
    if apply:
        conn.commit()
    return moved


def build_index(genes, db_path, skip_done=True, log_every=200,
                from_records=False, bulk=False):
    """Full/partial build over a gene list. RESUMABLE: genes already in gene_meta are
    skipped (idempotent + survives interruption). Per-gene failures are recorded as
    n=-1 and skipped, not fatal — re-run after deleting the -1 rows to retry them.

    from_records indexes each gene from its pickle, falling back to a live derivation
    for a gene that has none (which is how a gene whose records now arrive under an
    overlapping locus still gets indexed)."""
    import time
    conn = open_db(db_path, bulk=bulk)
    done = ({r["gene"] for r in conn.execute("SELECT gene FROM gene_meta")} if skip_done else set())
    todo = [g.upper() for g in genes if g.upper() not in done]
    total, failed, t0 = 0, 0, time.time()
    print(f"  {len(done)} already done, {len(todo)} to build", flush=True)
    for i, g in enumerate(todo, 1):
        try:
            recs = _records_from_pickle(g) if from_records else None
            total += index_gene(conn, g, recs=recs)
        except Exception as e:
            failed += 1
            conn.execute("INSERT OR REPLACE INTO gene_meta VALUES(?,?)", (g, -1))
            conn.commit()
            print(f"  ERR {g}: {str(e)[:80]}", flush=True)
        if i % log_every == 0:
            dt = time.time() - t0
            print(f"  {i}/{len(todo)} genes · {total} variants · {failed} failed · "
                  f"{dt:.0f}s · {i/dt:.2f} genes/s", flush=True)
    conn.close()
    print(f"  built {total} variants, {failed} genes failed", flush=True)
    return total


# ── read side (used by the live app) ────────────────────────────────────────────
def lookup(conn, key):
    """Normalized key → [variant rows]. 0, 1 or many (an rsID is position-level)."""
    rows = conn.execute(
        "SELECT v.* FROM alias a JOIN variant v ON v.vcv=a.vcv WHERE a.key=? "
        "ORDER BY v.gene, v.slug", (key.lower() if key else "",)).fetchall()
    return [dict(r) for r in rows]


def all_slugs(conn):
    return [r["slug"] for r in conn.execute("SELECT slug FROM variant ORDER BY slug")]


def genes(conn):
    """[(gene, n)] over ALL built genes (from gene_meta)."""
    return [(r["gene"], r["n"]) for r in
            conn.execute("SELECT gene, n FROM gene_meta ORDER BY gene")]


def gene_slugs(conn, gene):
    return [r["slug"] for r in conn.execute(
        "SELECT slug FROM variant WHERE gene=? ORDER BY slug", (gene.upper(),))]


def directory_genes(conn):
    """[(gene, variant_count)] for every gene that has at least one built variant —
    the /genes A-Z directory."""
    return [(r["gene"], r["n"]) for r in conn.execute(
        "SELECT gene, COUNT(*) n FROM variant GROUP BY gene ORDER BY gene")]


def suggest(conn, q, limit=8):
    """Type-ahead suggestions. A single token → matching GENES (prefix). A gene +
    partial change (e.g. 'PTEN R130') → matching VARIANTS via the alias keys. Returns
    [{kind, label, sub, url}] (url is relative to the app base)."""
    q = (q or "").strip()
    if len(q) < 2:
        return []
    toks = [t for t in re.split(r"[\s,]+", q) if t]
    gene_tok = next((t for t in toks if "." not in t and ">" not in t), None)
    rest = " ".join(t for t in toks if t != gene_tok).strip() if gene_tok else ""
    out = []
    # gene + partial change → variant suggestions (match the normalized alias keys)
    if gene_tok and rest:
        norm_gene = _norm(gene_tok)
        key = f"{norm_gene}-%{_norm_hgvs(rest)}%"
        # Bound the LIKE to this gene's key range so SQLite uses the alias(key) index instead
        # of scanning all ~23M keys: a case-insensitive LIKE alone cannot use a BINARY index,
        # but the fixed "<gene>-" prefix is an indexable range. The LIKE stays as the residual
        # filter, so results are identical — just ~two orders of magnitude faster.
        lo, hi = f"{norm_gene}-", f"{norm_gene}-￿"
        seen = set()
        # best-first: higher review tier, then stronger classification, then slug
        for r in conn.execute(
                "SELECT v.slug, v.gene, v.hgvs_p, v.hgvs_c, v.classification "
                "FROM alias a JOIN variant v ON v.vcv=a.vcv "
                "WHERE a.key >= ? AND a.key < ? AND a.key LIKE ? "
                "ORDER BY v.stars DESC, "
                "  CASE WHEN v.classification='Pathogenic' THEN 0 "
                "       WHEN v.classification LIKE 'Pathogenic/%' THEN 1 "
                "       WHEN v.classification LIKE 'Likely%' THEN 2 ELSE 3 END, v.slug "
                "LIMIT ?",
                (lo, hi, key, limit * 3)):
            if r["slug"] in seen:
                continue
            seen.add(r["slug"])
            out.append({"kind": "variant", "url": r["slug"], "sub": r["classification"],
                        "label": f"{r['gene']} {r['hgvs_p'] or r['hgvs_c']}"})
            if len(out) >= limit:
                break
        if out:
            return out
    # otherwise → gene prefix suggestions (most-populated first)
    pref = (gene_tok or toks[0]).upper() + "%"
    for r in conn.execute(
            "SELECT gene, n FROM gene_meta WHERE gene LIKE ? AND n>0 ORDER BY n DESC, gene LIMIT ?",
            (pref, limit)):
        out.append({"kind": "gene", "url": f"gene/{r['gene']}", "label": r["gene"],
                    "sub": f"{r['n']} variants"})
    return out


def set_rows(conn, slugs):
    """Resolve a list of requested slugs (canonical or alias) to light variant rows
    via the alias table — no per-gene build. Returns (found_rows, missing_slugs),
    order-preserving and deduped by VCV."""
    found, missing, seen = [], [], set()
    for s in slugs:
        r = conn.execute(
            "SELECT v.* FROM alias a JOIN variant v ON v.vcv=a.vcv WHERE a.key=? LIMIT 1",
            ((s or "").lower(),)).fetchone()
        if r and r["vcv"] not in seen:
            seen.add(r["vcv"])
            found.append(dict(r))
        elif not r:
            missing.append(s)
    return found, missing


def slug_flags(conn, slugs):
    """{slug: flag} for the given slugs (flag = disagreement category or None). One batched
    query over the INDEXED alias.key (+ vcv PK join) — `variant.slug` is not indexed, so a
    `WHERE slug=?` per slug is a full-table scan (~300ms each). Used to add a discordance
    cue to on-page cross-links, so it must be cheap."""
    keys = [(s or "").lower() for s in slugs if s]
    if not keys:
        return {}
    q = ("SELECT a.key, v.flag FROM alias a JOIN variant v ON v.vcv=a.vcv "
         "WHERE a.key IN (%s)" % ",".join("?" * len(keys)))
    return {key: flag for key, flag in conn.execute(q, keys).fetchall() if flag}


def gene_known_empty(conn, gene):
    """True if the index has already enumerated this gene and nothing was filed under
    it (gene_meta row present, n == 0). A caller must NOT fall through to a live build
    in that case: for a phantom symbol that is a full enumeration + enrichment of
    thousands of variants on the request path. Distinguished from "no row at all",
    which means we have never looked and a build is legitimate."""
    r = conn.execute("SELECT n FROM gene_meta WHERE gene=?", (gene.upper(),)).fetchone()
    return r is not None and (r["n"] or 0) == 0


def gene_count(conn, gene):
    r = conn.execute("SELECT n FROM gene_meta WHERE gene=?", (gene.upper(),)).fetchone()
    return (r["n"] if r else 0) or 0


def corpus_stats(conn):
    """Headline counts for the home page."""
    return {
        "variants": conn.execute("SELECT COUNT(*) FROM variant").fetchone()[0],
        "genes": conn.execute("SELECT COUNT(DISTINCT gene) FROM variant").fetchone()[0],
        "flagged": conn.execute("SELECT COUNT(*) FROM variant WHERE flag IS NOT NULL").fetchone()[0],
        # Real composition, so the home page can describe the corpus truthfully: it is
        # mostly VUS, not mostly P/LP (P/LP + conflicting is ~12%).
        "pathogenic": conn.execute(
            "SELECT COUNT(*) FROM variant WHERE classification LIKE 'Pathogenic%' "
            "OR classification LIKE 'Likely pathogenic%'").fetchone()[0],
        "vus": conn.execute(
            "SELECT COUNT(*) FROM variant WHERE classification LIKE '%ncertain significance%'"
        ).fetchone()[0],
    }


def gene_rows(conn, gene):
    """All light variant rows for a gene (for the /gene/{SYM} hub), best first
    (review stars desc, then slug)."""
    return [dict(r) for r in conn.execute(
        "SELECT slug, hgvs_p, hgvs_c, classification, stars, primary_condition, flag "
        "FROM variant WHERE gene=? ORDER BY stars DESC, slug", (gene.upper(),))]


# Sitemap inclusion gate: advertise to Google only pages with assertion criteria
# (>=1 star) AND a named condition. The thin 0-star / no-condition tail is still
# SERVED (the resolver answers any hit) — just not advertised, to avoid the
# scaled-thin-content risk on a young YMYL domain. Serving is NEVER gated here.
_SITEMAP_WHERE = "stars >= 1 AND primary_condition IS NOT NULL AND primary_condition != ''"


def sitemap_genes(conn):
    """[(gene, eligible_n)] — only genes with >=1 sitemap-eligible page."""
    return [(r["gene"], r["n"]) for r in conn.execute(
        f"SELECT gene, COUNT(*) n FROM variant WHERE {_SITEMAP_WHERE} GROUP BY gene ORDER BY gene")]


def sitemap_gene_slugs(conn, gene):
    return [r["slug"] for r in conn.execute(
        f"SELECT slug FROM variant WHERE gene=? AND {_SITEMAP_WHERE} ORDER BY slug", (gene.upper(),))]


def disagreements(conn, category=None, limit=None):
    q = "SELECT * FROM variant WHERE flag IS NOT NULL"
    args = []
    if category:
        q += " AND flag=?"
        args.append(category)
    q += " ORDER BY gene, slug"
    if limit:
        q += " LIMIT ?"
        args.append(limit)
    return [dict(r) for r in conn.execute(q, args)]


def stats(conn):
    n = conn.execute("SELECT COUNT(*) FROM variant").fetchone()[0]
    g = conn.execute("SELECT COUNT(*) FROM gene_meta").fetchone()[0]
    f = conn.execute("SELECT COUNT(*) FROM variant WHERE flag IS NOT NULL").fetchone()[0]
    return {"variants": n, "genes": g, "flagged": f}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Build the resolution index (resumable).")
    ap.add_argument("--genes-file", help="one gene symbol per line")
    ap.add_argument("--from-records", action="store_true",
                    help="index each gene from its records/*.pkl.gz instead of "
                         "re-deriving it from biobtree (~80x faster, identical output)")
    ap.add_argument("--bulk", action="store_true",
                    help="tune the DB for a full build into a throwaway file")
    ap.add_argument("--db", default=os.environ.get("INDEX_DB", "cache/index.db"))
    # Without this the CLI cannot express "reindex these genes": build_index skips any
    # gene already in gene_meta, which is what makes a full build resumable. A fix to a
    # readout that index_gene PERSISTS (variant.flag) has to be able to rewrite rows for
    # genes that are already done, and the stop-retained correction was the first that
    # needed it. index_gene already deletes and reinserts a gene's rows, so forcing is
    # idempotent, not additive.
    ap.add_argument("--force", action="store_true",
                    help="reindex genes already in gene_meta instead of skipping them "
                         "(for a correction to a persisted readout)")
    ap.add_argument("genes", nargs="*", help="gene symbols (or use --genes-file)")
    a = ap.parse_args()
    genes = a.genes
    if a.genes_file:
        genes = [ln.strip() for ln in open(a.genes_file) if ln.strip() and not ln.startswith("#")]
    print(f"building {a.db} over {len(genes)} genes (resumable)…", flush=True)
    build_index(genes, a.db, from_records=a.from_records, bulk=a.bulk,
                skip_done=not a.force)
    sz = os.path.getsize(a.db) / 1024 / 1024
    print(f"-> {a.db} ({sz:.1f} MB) | {stats(open_db(a.db))}")
