"""Atlas passthrough (Phase 1a).

The first step of moving Atlas into the app is **not** to re-render it. It is to make
the app answer the same URLs with the same bytes, under the same release headers, so
the URL semantics — 301, trailing slash, 404, `.md` twins, ETag — can be proven
independently of any renderer.

So this module serves the existing static tree verbatim:

    /atlas/gene/BRCA1/         → <root>/gene/BRCA1/index.html
    /atlas/gene/BRCA1          → 301 /atlas/gene/BRCA1/
    /atlas/gene/BRCA1/index.md → <root>/gene/BRCA1/index.md   (text/markdown)
    /atlas/<renamed-slug>/     → 301 to its successor, from the nginx table

Enabled only when `ATLAS_ROOT` is set, so a deployment that does not opt in behaves
exactly as before (Atlas then 404s from this app, as it does today).

Phase 1b replaces the file read with a pickle record and the fragment with the shared
shell; the routing and the gates built here stay.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import mimetypes
import os
import pickle
import re
import sqlite3
import threading
from pathlib import Path

ROOT = Path(os.environ.get("ATLAS_ROOT") or "/nonexistent")
REDIRECTS = Path(os.environ.get("ATLAS_REDIRECTS") or "/nonexistent")
CACHE = Path(os.environ.get("ATLAS_CACHE") or "/nonexistent")
INDEX = Path(os.environ.get("ATLAS_INDEX") or "/nonexistent")
ENABLED = ROOT.is_dir() or CACHE.is_dir()
CACHE_MB = int(os.environ.get("ATLAS_CACHE_MB") or 96)
# Set by configure() when the release manifest names an Atlas corpus. In that mode the
# index is the release's membership, so an entity it does not list is a 404 -- never a
# fall-through to whatever happens to be in the tree.
RELEASE = None
RELEASE_MODE = False
RELEASE_PROBLEMS: list[str] = []

_lock = threading.Lock()
# Ordered least-recently-used first, so eviction takes the tail instead of dropping the
# whole cache (the old code cleared everything when it hit the budget).
_lru: "dict[str, dict]" = __import__("collections").OrderedDict()
_lru_bytes = 0
_tls = threading.local()

_TYPES = {"gene", "disease", "drug"}
_MD = {".md": "text/markdown; charset=utf-8"}

_sha_cache: dict[tuple[str, int, int], str] = {}
_redirects: dict[str, str] | None = None


def enabled() -> bool:
    return ENABLED


def disable(reason: str = "") -> None:
    """Release mode with no Atlas corpus: env must not keep Atlas alive."""
    global ENABLED, RELEASE
    ENABLED = False
    RELEASE = None
    RELEASE_PROBLEMS[:] = [reason] if reason else []


def servable() -> bool:
    """True only when Atlas may actually be served.

    In release mode this is false whenever the corpus failed its anchors: a release
    must not advertise, resolve or compose pages that /atlas refuses to serve. Without
    this, a mismatch produced sitemap entries, resolver hits and redirects pointing at
    a 503 page -- worse than one visible deployment error.
    """
    return ENABLED and cache_enabled() and not RELEASE_PROBLEMS


def _resolve_path(path, cache_dir):
    """A manifest path, or the same file under the mounted cache.

    The manifest records the paths the build saw, which are host paths. A container
    mounts that directory somewhere else, so a path that does not exist here is
    retried by name under `CACHE_DIR/atlas` and then `CACHE_DIR` -- the same rule the
    structural-variant db already follows.
    """
    p = Path(path) if path else Path("/nonexistent")
    if p.exists() or not cache_dir:
        return p
    for cand in (Path(cache_dir) / "atlas" / p.name, Path(cache_dir) / p.name):
        if cand.exists():
            return cand
    return p


def configure(desc, cache_dir=None):
    """Adopt an Atlas corpus from the release manifest.

    Returns the list of problems found; an empty list means the files are the ones the
    manifest describes. `enabled()` is left False when the corpus is unusable, so a
    broken release serves "Atlas is not served" rather than stale or partial pages.
    """
    global ROOT, REDIRECTS, CACHE, INDEX, ENABLED, RELEASE, RELEASE_MODE
    global RELEASE_PROBLEMS, _lru, _lru_bytes, _tls, _redirects, _sha_cache
    if not desc:
        return []
    CACHE = _resolve_path(desc.get("cache"), cache_dir)
    INDEX = _resolve_path(desc.get("index_db"), cache_dir)
    ROOT = _resolve_path(desc.get("root"), cache_dir)
    REDIRECTS = _resolve_path(desc.get("redirects"), cache_dir)
    RELEASE = desc
    RELEASE_MODE = True
    # clear, do not replace: _lru is an OrderedDict and eviction needs its ordering.
    _lru.clear()
    _lru_bytes = 0
    _tls = threading.local()
    _redirects = None
    _sha_cache.clear()
    usable = CACHE.is_dir() and INDEX.is_file()
    ENABLED = usable
    if not usable:
        RELEASE_PROBLEMS[:] = [f"corpus unusable: cache={CACHE} index={INDEX}"]
        return list(RELEASE_PROBLEMS)
    from sugivariant import atlas_corpus
    RELEASE_PROBLEMS[:] = atlas_corpus.check(
        desc, cache=CACHE, index_db=INDEX, root=ROOT, redirects=REDIRECTS)
    return list(RELEASE_PROBLEMS)


def redirects() -> dict[str, str]:
    """{old path: new path} from the Phase 0 table, loaded once."""
    global _redirects
    if _redirects is None:
        _redirects = {}
        try:
            with open(REDIRECTS, encoding="utf-8") as f:
                for r in json.load(f).get("rules") or []:
                    src, dst = r.get("from"), r.get("to")
                    if src and dst:
                        _redirects[src] = dst
        except Exception:
            _redirects = {}
    return _redirects


def _safe(rel: str) -> str | None:
    """A tree-relative path, or None if it tries to escape the root."""
    # Only the leading slash: the trailing one is meaningful here (Atlas canonical
    # URLs end in "/"), and stripping it made the canonical redirect loop.
    rel = (rel or "").lstrip("/")
    if not rel:
        return ""
    if ".." in rel.split("/") or rel.startswith("/") or "\x00" in rel:
        return None
    return rel


def target_for(rel: str) -> tuple[str, str] | None:
    """('file', path) | ('redirect', to) | ('404', reason) for a tree-relative path.

    Kept separate from I/O so the URL rules are unit-testable without a corpus.
    """
    rel = _safe(rel)
    if rel is None:
        return ("404", "unsafe")
    public = "/atlas/" + rel
    table = redirects()
    # The rename table is consulted first, exactly as nginx does, for both the
    # slash and non-slash forms it contains.
    for key in (public, public.rstrip("/"), public.rstrip("/") + "/"):
        if key in table:
            return ("redirect", table[key])
    if rel == "":
        return ("file", "index.html")
    clean = rel.rstrip("/")
    last = clean.rsplit("/", 1)[-1]
    if last == "index.md":
        return ("file", clean)
    if "." in last and not last.endswith(".html"):
        # any other file (assets) is served from the tree as-is
        return ("file", clean)
    if last == "index.html":
        # /atlas/gene/BRCA1/index.html is the same page as /atlas/gene/BRCA1/; send it
        # to the canonical form instead of 301ing it to ".../index.html/".
        return ("redirect", public[:-len("index.html")])
    if not public.endswith("/"):
        # Atlas canonical form is the trailing slash.
        return ("redirect", public + "/")
    return ("file", clean + "/index.html")


def etag_for(path: Path) -> str:
    st = path.stat()
    key = (str(path), st.st_mtime_ns, st.st_size)
    hit = _sha_cache.get(key)
    if hit:
        return hit
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    digest = '"' + h.hexdigest()[:32] + '"'
    if len(_sha_cache) > 20000:          # bounded; pages are re-hashed after eviction
        _sha_cache.clear()
    _sha_cache[key] = digest
    return digest


def cache_enabled() -> bool:
    return CACHE.is_dir() and INDEX.is_file()


def _index_db():
    """One read-only connection PER THREAD.

    A shared connection with check_same_thread=False raised
    `sqlite3.InterfaceError: bad parameter or other API misuse` under the concurrent
    verifier (and would under any threaded server), which surfaced as sporadic 404/500
    on perfectly good entities.
    """
    db = getattr(_tls, "db", None)
    if db is None:
        db = sqlite3.connect(f"file:{INDEX}?mode=ro", uri=True)
        db.row_factory = sqlite3.Row
        _tls.db = db
    return db


def has_entity(etype: str, slug: str) -> bool:
    if not cache_enabled():
        return False
    row = _index_db().execute(
        "SELECT 1 FROM entity WHERE type=? AND slug=? LIMIT 1", (etype, slug)).fetchone()
    return row is not None


def row_for(etype: str, slug: str):
    if not cache_enabled():
        return None
    return _index_db().execute(
        "SELECT * FROM entity WHERE type=? AND slug=?", (etype, slug)).fetchone()


def count() -> int:
    """Entities in the corpus (0 when there is none)."""
    if not cache_enabled():
        return 0
    row = _index_db().execute("SELECT COUNT(*) FROM entity").fetchone()
    return int(row[0]) if row else 0


def type_counts() -> dict:
    """{type: entities} for the entry page."""
    if not cache_enabled():
        return {}
    rows = _index_db().execute(
        "SELECT type, COUNT(*) FROM entity GROUP BY type").fetchall()
    return {r[0]: r[1] for r in rows}


def sitemap_entities(etype: str) -> list[tuple[str, str | None]]:
    """(slug, lastmod) for one entity type, in slug order, for the sitemaps."""
    if not cache_enabled():
        return []
    return [(r[0], r[1]) for r in _index_db().execute(
        "SELECT slug, lastmod FROM entity WHERE type=? ORDER BY slug", (etype,))]


def slugs(offset: int, limit: int) -> list[tuple[str, str]]:
    """A stable page of (type, slug), for the sitemap chunks."""
    if not cache_enabled() or offset < 0 or limit <= 0:
        return []
    rows = _index_db().execute(
        "SELECT type, slug FROM entity ORDER BY type, slug LIMIT ? OFFSET ?",
        (limit, offset)).fetchall()
    return [(r[0], r[1]) for r in rows]


def slugify(text: str) -> str:
    """Atlas slugs: lowercase, runs of non-alphanumerics collapsed to one hyphen."""
    return re.sub(r"[^a-z0-9]+", "-", (text or "").lower()).strip("-")


def normalize_name(name: str) -> str:
    """Atlas's search normalisation: lowercase, punctuation to one space.

    The alias table is keyed this way because the tree's `manifest.json` is.
    """
    return re.sub(r"[^a-z0-9]+", " ", (name or "").lower()).strip()


def canonical_slug(symbol: str, etype: str = "gene") -> str | None:
    """The corpus's own casing of a symbol (C6orf89, not C6ORF89).

    HGNC symbols are mixed case and the HGNC lookup is case-insensitive, so a request
    for /gene/C6orf89 works but the symbol we keep is the uppercased one -- and the
    Atlas page it links to is /atlas/gene/C6orf89/ (case-sensitive slug). Ask the index
    for the slug it actually stores.
    """
    if not cache_enabled() or not symbol:
        return None
    row = _index_db().execute(
        "SELECT slug FROM entity WHERE type=? AND lower(slug)=lower(?) LIMIT 1",
        (etype, symbol)).fetchone()
    return row[0] if row else None


def find(query: str, limit: int = 5) -> list[dict]:
    """Entities matching a free-text query: exact name/synonym first, then title.

    Deliberately not fuzzy. "carasil syndrome" resolves because the alias table
    carries the synonym; "CARASIL2" resolves to the same disease; a near-miss
    returns nothing rather than a neighbour. Several hits are the caller's problem.
    """
    if not cache_enabled():
        return []
    q = (query or "").strip()
    # A single character is not a query: it made the LIKE scan all 216k alias rows for
    # every anonymous request, and `%` matched everything.
    if len(q) < 2:
        return []
    key = normalize_name(q)
    like = "%" + q.lower().replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_") + "%"
    db = _index_db()
    sql_alias = """
        WITH hits(type, slug, rank) AS (
            SELECT type, slug, 3 FROM entity WHERE lower(slug) = lower(?)
            UNION ALL
            SELECT type, slug, 3 FROM alias WHERE key = ?
            UNION ALL
            SELECT type, slug, 1 FROM entity WHERE lower(title) LIKE ? ESCAPE '\\'
        )
        SELECT e.type, e.slug, e.title,
               (SELECT a.name FROM alias a
                 WHERE a.type = e.type AND a.slug = e.slug LIMIT 1) AS name,
               e.canonical, e.bytes, MAX(h.rank) AS rank
        FROM hits h JOIN entity e ON e.type = h.type AND e.slug = h.slug
        GROUP BY e.type, e.slug
        ORDER BY rank DESC, (e.type = 'gene') DESC, length(e.slug), e.slug
        LIMIT ?"""
    sql_plain = """
        SELECT type, slug, title, NULL AS name, canonical, bytes,
               CASE WHEN lower(slug) = lower(?) THEN 3 ELSE 1 END AS rank
        FROM entity WHERE lower(slug) = lower(?) OR lower(title) LIKE ? ESCAPE '\\'
        ORDER BY rank DESC, (type = 'gene') DESC, length(slug), slug LIMIT ?"""
    try:
        rows = db.execute(sql_alias, (q, key, like, max(1, limit))).fetchall()
    except sqlite3.Error:
        # An index built before the alias table existed still resolves by slug/title.
        rows = db.execute(sql_plain, (q, q, like, max(1, limit))).fetchall()
    return [{"type": r[0], "slug": r[1], "title": r[2],
             "name": r[3] or r[1], "canonical": r[4], "bytes": r[5]} for r in rows]


def _touch(key: str) -> None:
    """Mark a key as recently used (a plain dict in tests has no ordering)."""
    move = getattr(_lru, "move_to_end", None)
    if move:
        move(key)


def entity(etype: str, slug: str) -> dict | None:
    """One entity record, from the LRU or its pickle."""
    global _lru_bytes
    key = f"{etype}/{slug}"
    with _lock:
        rec = _lru.get(key)
        if rec is not None:
            _touch(key)
            return rec
    row = row_for(etype, slug)
    if row is None:
        return None
    path = CACHE / row["path"]
    try:
        with gzip.open(path, "rb") as f:
            rec = pickle.load(f)
    except Exception:
        return None
    # Both halves of the record are held in memory; counting only body_html
    # under-reported real usage by ~1.7x.
    size = len(rec.get("body_html") or "") + len(rec.get("body_md") or "")
    with _lock:
        budget = CACHE_MB * 1024 * 1024
        while _lru and _lru_bytes + size > budget:
            try:
                _old, _old_rec = _lru.popitem(last=False)
            except TypeError:      # a plain dict (a test double): any order will do
                _old, _old_rec = _lru.popitem()
            _lru_bytes -= (len(_old_rec.get("body_html") or "")
                           + len(_old_rec.get("body_md") or ""))
        _lru[key] = rec
        _touch(key)
        _lru_bytes += size
    return rec


def excerpt(rec, limit=200):
    """The meta description.

    Prefer the description the static build wrote into <head> (stored in the record).
    Falling back to the body must start at the first paragraph: the fragment opens with
    the feedback link, breadcrumb and header, which previously produced a description
    like "Send feedback Atlas / Gene / BRCA1 ... On this page Summary".
    """
    desc = (rec.get("description") or "").strip()
    if desc:
        return desc if len(desc) <= limit else desc[:limit].rsplit(" ", 1)[0] + "…"
    body = rec.get("body_html") or ""
    m = re.search(r"<div class=[\"']?entity-body[\"']?[^>]*>(.*)", body, re.S)
    body = m.group(1) if m else body
    m = re.search(r"<p\b[^>]*>(.*?)</p>", body, re.S)
    if m:
        body = m.group(1)
    text = re.sub(r"<[^>]+>", " ", body)
    text = re.sub(r"\s+", " ", text).strip()
    if not text:
        return rec.get("title") or ""
    if len(text) <= limit:
        return text
    return text[:limit].rsplit(" ", 1)[0] + "…"


_SITE_ROOTS = ("atlas/", "sitemap", "genes", "gene/", "set", "sv", "about", "method",
               "static/")
_MD_ROOTS = tuple("/" + r for r in _SITE_ROOTS)


def rewrite_links(text: str, base: str) -> str:
    """Point the corpus's internal links through `base` (empty in production).

    The stored fragments, markdown twins and wrapped pages carry absolute paths
    (`/atlas/...`, and a few site paths such as `/sitemap.xml`) because they came from
    a site served at the root. Behind the dev proxy the app lives under `/variant`, so
    those links must keep the prefix or they leave the deployment. Only known site
    roots are rewritten: a blanket rule would double-prefix links that already carry
    `/variant/`.
    """
    if not base:
        return text
    text = re.sub(r"(href|src)=([\"\']?)/atlas/",
                  lambda m: f"{m.group(1)}={m.group(2)}{base}/atlas/", text)

    def _root(m):
        path = m.group(3)
        if not path.startswith(_SITE_ROOTS):
            return m.group(0)
        return f"{m.group(1)}={m.group(2)}{base}/{path}"

    text = re.sub(r"(href|action)=([\"\']?)/([^\"\'\s>]*)", _root, text)

    def _md(m):
        path = m.group(1)
        return f"]({base}{path})" if path.startswith(_MD_ROOTS) else m.group(0)

    return re.sub(r"\]\((/[^)\s]+)\)", _md, text)


_BADGE = re.compile(r"(<span class=[\"']?entity-kind-badge[^>]*>.*?</span>)", re.S | re.I)


def add_variant_link(html: str, gene: str, n: int, base: str = "") -> str:
    """A light "N variant pages" link beside the gene badge on an Atlas gene page.

    This replaces a full-width callout box: the link belongs with the title, not above
    the page. Injection is the only way to put app chrome inside the stored fragment
    without re-rendering it, and it is anchored on the badge so a build without the
    badge simply gets no link.
    """
    if n <= 0:
        return html
    label = f"{n:,} variant page" + ("s" if n != 1 else "")
    link = (f'<a class="entity-variant-link" href="{base}/gene/{gene}" '
            f'title="{label} with classification and evidence">'
            f'{label} →</a>')
    if _BADGE.search(html):
        return _BADGE.sub(lambda m: m.group(1) + link, html, count=1)
    # A build without the kind badge: put it after the title, which every entity has.
    h1 = re.search(r"</h1>", html, re.I)
    if h1:
        return html[:h1.end()] + link + html[h1.end():]
    return link + html


def built_at():
    """The corpus build date, from the release block or the index itself."""
    desc = RELEASE or {}
    if desc.get("built_at"):
        return str(desc["built_at"])[:10]
    if not cache_enabled():
        return ""
    try:
        row = _index_db().execute(
            "SELECT value FROM meta WHERE key='built_at'").fetchone()
        return (row[0] or "")[:10] if row else ""
    except Exception:
        return ""


_MAIN = re.compile(r"<main\b[^>]*>.*?</main>", re.S | re.I)
_TITLE = re.compile(r"<title>(.*?)</title>", re.S | re.I)
_DESC = re.compile(r"<meta[^>]*name=[\"']?description[\"']?[^>]*content=[\"']([^\"']*)", re.I)
_CANON = re.compile(r"<link[^>]*rel=[\"']?canonical[\"']?[^>]*href=[\"']?([^\"'\s>]+)", re.I)


def section(rel: str) -> dict | None:
    """A site-level Atlas page (a type index, about, sources) as a <main> fragment.

    These pages are not entities, so they have no pickle; they still belong inside the
    app shell once the menu points at them. Only `<main>` is taken -- the page's own
    header, nav and footer are the old site, which is what the wrapper replaces.
    """
    rel = _safe(rel)
    if rel is None:
        return None
    path = ROOT / rel / "index.html"
    if not path.is_file():
        return None
    html = path.read_text(encoding="utf-8", errors="replace")
    m = _MAIN.search(html)
    if not m:
        return None
    # The shell already renders a <main id="main-content">; nesting the page's own one
    # inside it duplicates the landmark and the id.
    inner = re.sub(r"^<main\b[^>]*>", "", m.group(0), count=1, flags=re.I)
    inner = re.sub(r"</main>\s*$", "", inner, flags=re.I)
    title = (_TITLE.search(html).group(1) if _TITLE.search(html) else rel)
    title = title.split(" · ")[0].strip()
    desc = _DESC.search(html)
    canon = _CANON.search(html)
    return {"html": inner, "title": title,
            "description": desc.group(1) if desc else title,
            "canonical": canon.group(1) if canon else None}


def read(rel: str):
    """(bytes, content_type, etag) for a tree-relative path, or None if absent."""
    rel = _safe(rel)
    if rel is None:
        return None
    path = ROOT / rel
    if not path.is_file():
        return None
    # Serve the file as what it is. Returning text/html for everything made the
    # preprint's main.css and its SVG figures unusable behind `X-Content-Type-Options:
    # nosniff`, and routed the 13 MB manifest.json through the HTML ETag middleware.
    ctype = _MD.get(path.suffix.lower()) or mimetypes.guess_type(path.name)[0] \
        or "application/octet-stream"
    if ctype.startswith("text/") or ctype in ("application/json", "image/svg+xml"):
        ctype += "; charset=utf-8" if ctype.startswith("text/") else ""
    return path.read_bytes(), ctype, etag_for(path)
