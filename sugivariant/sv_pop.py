"""gnomAD-SV population frequency for the structural-variant corpus.

A side table, not a column on `sv.db`: the SV corpus is 83k rows and rebuilt
rarely, while this annotation is derived and can be regenerated on its own. The
app reads `<cache>/sv_pop.db` if present and shows nothing if it is not — an
unannotated page must not claim "no population SV".

Matching rule: same `svtype` and reciprocal overlap >= 0.8 on BOTH intervals. A
loose "any overlap" match is wrong here: two deletions that share one base are
not the same event, and reporting the other one's frequency as this variant's
would be a §8 error. BND rows are excluded entirely (not interval-indexed; their
`start`/`end` may be mate coordinates).

The page therefore says "an overlapping population SV, X% (grpmax Y%)", never
"the frequency of this variant".
"""
import os
import sqlite3
import sys
import time

SCHEMA = """
CREATE TABLE IF NOT EXISTS pop(
  nssv TEXT PRIMARY KEY,
  svtype TEXT,
  gnomad_id TEXT,
  af REAL,
  grpmax REAL,
  overlap REAL,
  checked_at TEXT);
"""

MATCH_TYPES = ("DEL", "DUP", "INS")
MIN_OVERLAP = 0.8


def _norm_chrom(c):
    c = str(c or "").strip()
    return c[3:] if c.lower().startswith("chr") else c


def _span(start, end):
    """(lo, hi) for an interval; a one-base interval still has length 1."""
    lo, hi = int(start), int(end)
    if lo > hi:
        lo, hi = hi, lo
    return lo, max(hi, lo + 1)


def recip_overlap(a, b):
    """Larger of the two one-sided overlaps? No — the SMALLER, so both intervals
    must be mostly contained in the other. a, b = (chrom, start, end)."""
    if _norm_chrom(a[0]) != _norm_chrom(b[0]):
        return 0.0
    a1, a2 = _span(a[1], a[2])
    b1, b2 = _span(b[1], b[2])
    inter = min(a2, b2) - max(a1, b1)
    if inter <= 0:
        return 0.0
    return min(inter / (a2 - a1), inter / (b2 - b1))


def best_match(sv, rows):
    """Best gnomAD-SV row for one SV, or None. `sv` = dict(chrom,start,end,svtype);
    `rows` = gnomAD-SV dicts with chromosome/start/end/svtype/af/grpmax_af."""
    st = (sv.get("svtype") or "").upper()
    if st not in MATCH_TYPES:
        return None
    ours = (sv.get("chrom"), sv.get("start"), sv.get("end"))
    best = None
    for r in rows:
        if (r.get("svtype") or "").upper() != st:
            continue
        ovl = recip_overlap(ours, (r.get("chromosome"), r.get("start"), r.get("end")))
        if ovl < MIN_OVERLAP:
            continue
        try:
            grpmax = float(r.get("grpmax_af") or 0)
        except (TypeError, ValueError):
            grpmax = 0.0
        cand = {"id": r.get("id"), "af": float(r.get("af") or 0),
                "grpmax": grpmax, "overlap": ovl, "svtype": st}
        if best is None or (cand["overlap"], cand["grpmax"]) > (best["overlap"], best["grpmax"]):
            best = cand
    return best


def _pct(x):
    if x is None:
        return None
    x = float(x)
    if x == 0:
        return "0%"
    pct = x * 100
    # Percentages this small are the normal case for SVs; 0.0008% reads better
    # than 8.00e-04%, and still degrades to scientific past 4 significant digits.
    return f"{pct:.4g}%" if pct < 1 else f"{pct:.3g}%"


def format_pop(pop):
    """Display strings for the page, or None when the SV was never checked."""
    if pop is None:
        return None
    if not pop.get("id"):
        return {"matched": False}
    return {"matched": True,
            "af": _pct(pop.get("af")),
            "grpmax": _pct(pop.get("grpmax")),
            "overlap": f"{round(100 * float(pop.get('overlap') or 0))}%",
            "id": pop.get("id")}


def lookup(conn, nssv):
    row = conn.execute(
        "SELECT gnomad_id, af, grpmax, overlap, svtype FROM pop WHERE nssv=?",
        (nssv,)).fetchone()
    if row is None:
        return None                     # not annotated: say nothing
    return {"id": row[0], "af": row[1], "grpmax": row[2], "overlap": row[3],
            "svtype": row[4]}


def build(sv_db, out, genes=None, limit=None, verbose=True):
    """Annotate every SV in `sv_db` against the gnomAD-SV rows of its gene(s).

    One `>>hgnc>>gnomad_sv` call per gene; an SV linked to several genes keeps the
    best match seen. Writes a row for every SV that was checked (unmatched ones
    with a NULL gnomad_id), so the page can distinguish "checked, no overlap" from
    "not annotated".
    """
    from sugibiobtree import map_all
    src = sqlite3.connect(f"file:{sv_db}?mode=ro", uri=True)
    s = src.cursor()
    sv_rows = {r[0]: {"nssv": r[0], "chrom": r[1], "start": r[2], "end": r[3],
                      "svtype": r[4]}
               for r in s.execute("SELECT nssv, chrom, start, end, svtype FROM sv")}
    pairs = s.execute("SELECT DISTINCT gene, nssv FROM sv_gene").fetchall()
    by_gene = {}
    for g, n in pairs:
        by_gene.setdefault(g, []).append(n)
    src.close()

    out_c = sqlite3.connect(out)
    out_c.executescript(SCHEMA)
    done = {r[0] for r in out_c.execute("SELECT nssv FROM pop")}
    genes = sorted(by_gene) if genes is None else [g for g in genes if g in by_gene]
    if limit:
        genes = genes[:limit]
    stamp = time.strftime("%Y-%m-%dT%H:%M:%S")
    checked = 0
    for i, g in enumerate(genes, 1):
        todo = [n for n in by_gene[g] if n not in done]
        if not todo:
            continue
        try:
            rows = [r for r in map_all(g, ">>hgnc>>gnomad_sv", cap=None)
                    if (r.get("svtype") or "").upper() != "BND"]
        except Exception as e:
            print(f"  {g}: gnomad_sv lookup failed ({str(e)[:60]}) — left unannotated",
                  file=sys.stderr)
            continue
        for n in todo:
            sv = sv_rows.get(n)
            if not sv:
                continue
            best = best_match(sv, rows)
            out_c.execute(
                "INSERT OR REPLACE INTO pop VALUES(?,?,?,?,?,?,?)",
                (n, sv["svtype"], best["id"] if best else None,
                 best["af"] if best else None, best["grpmax"] if best else None,
                 best["overlap"] if best else None, stamp))
            done.add(n)
            checked += 1
        out_c.commit()
        if verbose and (i % 200 == 0 or i == len(genes)):
            print(f"  {i}/{len(genes)} genes · {checked} SVs checked", flush=True)
    out_c.commit()
    out_c.close()
    return checked


def _main(argv):
    import argparse
    ap = argparse.ArgumentParser(prog="sv_pop")
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--sv-db", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--genes", help="comma-separated symbols (default: all)")
    b.add_argument("--limit", type=int)
    a = ap.parse_args(argv)
    genes = [g.strip().upper() for g in a.genes.split(",")] if a.genes else None
    n = build(a.sv_db, a.out, genes=genes, limit=a.limit)
    print(f"annotated {n} SVs -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(_main(sys.argv[1:]))
